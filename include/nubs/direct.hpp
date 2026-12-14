#pragma once
#include "compact.hpp"
#include "pva_grid.hpp"

namespace nubs
{
// Direct uses derivative controls at every sample. Jets evaluates the same
// controls only at the left knot. Separate is a materialized control experiment.
enum class Sampling
{
    Direct,
    Jets,
    Separate,
    JoinedDirect,
    JoinedJets
};

template <int S, class Interior = detail::CompactBandLU<S - 1>> class DirectTrajectory
{
    using Core = CompactTrajectory<S, Interior>;
    static constexpr int P = 2 * S - 1;
    using Row = Eigen::RowVector3d;
    using Block = typename Core::PolynomialCoefficients;
    using Band = std::array<double, P>;
    using Net = std::vector<Row>;
    using Local = std::array<Row, P + 1>;
    // Triangular Cox basis by degree, all on the same knot interval.
    struct Basis
    {
        double w[(P + 1) * (P + 2) / 2];
        double *level(int d) { return w + d * (d + 1) / 2; }
        const double *level(int d) const { return w + d * (d + 1) / 2; }
    };
    struct Sample
    {
        Basis basis;
        Eigen::Matrix3d x, g;
        Row jerk;
    };
    struct GridNode
    {
        double alpha, weight;
    };
    Core core;
    std::vector<Band> rows, inv;
    std::array<Net, P> derivative;
    std::vector<GridNode> grid;
    std::vector<Basis> unitGrid;
    std::vector<Sample> staged;
    int cachedPieces = 0;
    PvaGrid<S> jetGrid;
    Eigen::VectorXd explicitTime, dt, energyTime;
    Eigen::MatrixXd energyPoints;
    typename Core::Blocks fallbackSeeds;

    const Net &net(int r) const { return r == 0 ? core.c : derivative[r - 1]; }

    // inv[j][d-1] is 1/(u_(j+p+1)-u_(j+p+1-d)). Local distances
    // avoid cancellation from subtracting cumulative knot times.
    void widths()
    {
        inv.resize(core.m + P - 1);
        for (int j = 0; j < core.m + P - 1; j++)
        {
            double width = 0;
            for (int d = 1; d <= P; d++)
            {
                width += core.pad(j + P + 1 - d);
                if (j < core.m + d - 1)
                    inv[j][d - 1] = 1 / width;
            }
        }
    }
    void basis(int i, double alpha, Basis &b) const
    {
        double left[P], right[P];
        left[0] = alpha * core.times(i);
        right[0] = (1 - alpha) * core.times(i);
        for (int k = 1; k < P; k++)
        {
            left[k] = left[k - 1] + core.pad(P + i - k);
            right[k] = right[k - 1] + core.pad(P + i + k);
        }
        b.w[0] = 1;
        for (int d = 1; d <= P; d++)
        {
            auto from = b.level(d - 1);
            auto to = b.level(d);
            double carry = 0;
            for (int k = 0; k < d; k++)
            {
                double split = from[k] * inv[i + k][d - 1];
                to[k] = carry + right[k] * split;
                carry = left[d - 1 - k] * split;
            }
            to[d] = carry;
        }
    }
    void generateImpl(const Eigen::MatrixXd &q, const Eigen::MatrixXd &head, const Eigen::MatrixXd &tail,
                      const Eigen::VectorXd &h, bool uniform)
    {
        bool reuse = core.prepare(q, head, tail, h, uniform);
        if (core.fallback)
            return;
        const int m = core.m;
        widths();
        if (!reuse)
        {
            rows.resize(m);
            core.interior.resize(m - 1);
            for (int i = 1; i < m; i++)
            {
                Basis b;
                basis(i, 0, b);
                Band band;
                for (int k = 0; k < P; k++)
                {
                    rows[i][k] = b.level(P)[k];
                    band[k] = (i + k >= S && i + k < m + S - 1) ? rows[i][k] : 0;
                }
                core.interior.setRow(i - 1, band);
            }
            core.interior.factor();
        }
        core.interpolate(q, [&](int i, int k) { return rows[i][k]; });
        for (int r = 1; r <= P; r++)
        {
            const int d = P - r + 1;
            const auto &prev = net(r - 1);
            auto &out = derivative[r - 1];
            out.resize(m + d - 1);
            for (int j = 0; j < m + d - 1; j++)
                out[j] = (d * inv[j][d - 1]) * (prev[j + 1] - prev[j]);
        }
        core.ready = true;
    }
    // On a uniform mesh there are at most 2p-1 distinct neighborhoods.
    int slot(int i) const
    {
        if (core.m <= 2 * P - 1 || i < P - 1)
            return i;
        return std::max(P - 1, 2 * P - 1 - (core.m - i));
    }
    void prepareGrid(int intervals)
    {
        if (grid.size() != size_t(intervals) + 1)
        {
            grid.resize(size_t(intervals) + 1);
            for (int j = 0; j <= intervals; j++)
                grid[j] = {double(j) / intervals, (j == 0 || j == intervals ? 0.5 : 1.) / intervals};
            cachedPieces = 0;
        }
        if (core.unitMaps && cachedPieces != core.m)
        {
            int count = std::min(core.m, 2 * P - 1);
            unitGrid.resize(count * grid.size());
            for (int k = 0; k < count; k++)
            {
                int i = k < P ? k : core.m - count + k;
                for (size_t j = 0; j < grid.size(); j++)
                    basis(i, grid[j].alpha, unitGrid[k * grid.size() + j]);
            }
            cachedPieces = core.m;
        }
    }
    Row evaluateNet(int i, int r, const Basis &b) const
    {
        const auto &v = net(r);
        const int d = P - r;
        const double *w = b.level(d);
        Row x = w[0] * v[i];
        for (int k = 1; k <= d; k++)
            x += w[k] * v[i + k];
        return x;
    }
    template <bool Total> void state(int i, const Basis &b, Sample &u) const
    {
        u.x.row(0) = evaluateNet(i, 0, b);
        u.x.row(1) = evaluateNet(i, 1, b);
        u.x.row(2) = evaluateNet(i, 2, b);
        if constexpr (!Total)
            u.jerk = evaluateNet(i, 3, b);
    }
    // Fixed-physical-time VJP. Each finite difference sends opposite
    // contributions to the two controls of the preceding level.
    void lower(int i, int r, const Local &from, Local &to) const
    {
        const int d = P - r + 1;
        for (int k = 0; k < d; k++)
        {
            const Row seed = (d * inv[i + k][d - 1]) * from[k];
            to[k] -= seed;
            to[k + 1] += seed;
        }
    }
    using Seeds = std::array<Local, 3>;
    static void scatter(const Basis &b, const Eigen::Matrix3d &g, Seeds &seed)
    {
#if defined(__GNUC__) && !defined(__clang__)
#pragma GCC unroll 3
#endif
        for (int r = 0; r < 3; r++)
        {
            const double *w = b.level(P - r);
            for (int k = 0; k <= P - r; k++)
                seed[r][k] += w[k] * g.row(r);
        }
    }
    template <bool Total, class Loss>
    static void penalty(const GridNode &node, double t, double h, Loss &loss, Sample &u, double &value,
                        double &dh, double &start)
    {
        double ft;
        const double local = loss(t + node.alpha * h, u.x, u.g, ft);
        const double measure = node.weight * h;
        value += measure * local;
        ft *= measure;
        start += ft;
        dh += node.weight * local + node.alpha * ft;
        if constexpr (Total)
            dh -= node.weight * (u.g.row(1).dot(u.x.row(1)) + 2 * u.g.row(2).dot(u.x.row(2)));
        else
            dh += node.alpha * measure *
                  (u.g.row(0).dot(u.x.row(1)) + u.g.row(1).dot(u.x.row(2)) + u.g.row(2).dot(u.jerk));
        u.g *= measure;
    }
    // Interior knots are C2 or smoother. Assign the sum of their two
    // trapezoid weights to the right span, keeping both measure derivatives.
    template <bool Scale, class Loss>
    Eigen::Matrix3d knot(int i, double t, double w, Loss &loss, const Local &jet, double &value)
    {
        Eigen::Matrix3d x, g;
        for (int r = 0; r < 3; r++)
            x.row(r) = jet[r];
        double ft;
        const double local = loss(t, x, g, ft);
        const double measure = w * (core.times(i) + (i ? core.times(i - 1) : 0.));
        value += measure * local;
        explicitTime(i) += measure * ft;
        dt(i) += w * local;
        if (i)
            dt(i - 1) += w * local;
        g *= measure;
        if constexpr (Scale)
            dt(i) -= (g.row(1).dot(jet[1]) + 2 * g.row(2).dot(jet[2])) / core.times(i);
        return g;
    }
    template <bool Total, bool Separate, bool Joined, class Loss>
    void sample(int i, double t, Loss &loss, double &value, Local &z, const Basis &startBasis, const Local &jet)
    {
        Seeds seed;
        for (int r = 0; r < 3; r++)
            for (int k = 0; k <= P - r; k++)
                seed[r][k].setZero();
        if constexpr (Joined)
            scatter(startBasis, knot<Total>(i, t, grid[0].weight, loss, jet, value), seed);
        const size_t offset = slot(i) * grid.size();
        const size_t end = grid.size() - (Joined && i + 1 < core.m);
        for (size_t j = int(Joined); j < end; j++)
        {
            if constexpr (Separate)
            {
                const auto &u = staged[i * grid.size() + j];
                scatter(u.basis, u.g, seed);
            }
            else
            {
                Sample u;
                if (!core.unitMaps)
                    basis(i, grid[j].alpha, u.basis);
                const Basis &b = core.unitMaps ? unitGrid[offset + j] : u.basis;
                state<Total>(i, b, u);
                penalty<Total>(grid[j], t, core.times(i), loss, u, value, dt(i), explicitTime(i));
                scatter(b, u.g, seed);
            }
        }
        lower(i, 2, seed[2], seed[1]);
        lower(i, 1, seed[1], seed[0]);
        z = seed[0];
    }
    template <bool Total, class Loss> void materialize(Loss &loss, double &value)
    {
        staged.resize(core.m * grid.size());
        for (int i = 0; i < core.m; i++)
            for (size_t j = 0; j < grid.size(); j++)
            {
                auto &u = staged[i * grid.size() + j];
                if (core.unitMaps)
                    u.basis = unitGrid[slot(i) * grid.size() + j];
                else
                    basis(i, grid[j].alpha, u.basis);
                state<Total>(i, u.basis, u);
            }
        double t = 0;
        for (int i = 0; i < core.m; i++)
        {
            for (size_t j = 0; j < grid.size(); j++)
                penalty<Total>(grid[j], t, core.times(i), loss, staged[i * grid.size() + j], value, dt(i),
                               explicitTime(i));
            t += core.times(i);
        }
    }
    // Compose a normalized Taylor polynomial with the grid on the stack.
    // No extraction matrix or array of span coefficient gradients survives.
    template <bool Total, bool Joined, class Loss>
    void sampleJets(int i, double t, int intervals, Loss &loss, const Basis &b, const Local &jet, double &value,
                    Local &z)
    {
        const double h = core.times(i);
        Block a, da = Block::Zero();
        double scale[P + 1];
        scale[0] = 1;
        for (int r = 1; r <= P; r++)
            scale[r] = scale[r - 1] * h / r;
        for (int r = 0; r <= P; r++)
            a.row(r) = scale[r] * jet[r];
        if constexpr (Joined)
        {
            auto g = knot<true>(i, t, 0.5 / intervals, loss, jet, value);
            da.row(0) = g.row(0);
            da.row(1) = g.row(1) / h;
            da.row(2) = (2 / (h * h)) * g.row(2);
        }
        jetGrid.accumulate(a, t, h, loss, value, da, dt(i), explicitTime(i), Joined, Joined && i + 1 < core.m);
        // In-place transpose of the derivative ladder. At degree d,
        // z holds d rows from the preceding (higher derivative) level.
        double radial = 0;
        for (int r = P; r >= 0; r--)
        {
            const int d = P - r;
            if constexpr (!Total)
                radial += r * da.row(r).dot(a.row(r));
            const Row g = scale[r] * da.row(r);
            Row carry = Row::Zero();
            for (int k = 0; k < d; k++)
            {
                Row next = (d * inv[i + k][d - 1]) * z[k];
                z[k] = b.level(d)[k] * g + carry - next;
                carry = next;
            }
            z[d] = d ? carry : g; // last basis of every positive degree vanishes at the left knot
        }
        if constexpr (!Total)
            dt(i) += radial / h;
    }
    void suffix()
    {
        double sum = 0;
        for (int i = core.m - 1; i >= 0; i--)
        {
            dt(i) += sum;
            sum += explicitTime(i);
        }
    }
    template <bool Total, class Loss>
    double fallback(int intervals, Loss &loss, Eigen::MatrixXd &q, Eigen::VectorXd &time, double &total,
                    double value, double weight)
    {
        jetGrid.reset(intervals);
        const auto &a = core.reference.normalizedCoefficients();
        fallbackSeeds.assign(core.m, Block::Zero());
        double t = 0;
        for (int i = 0; i < core.m; i++)
        {
            jetGrid.accumulate(a[i], t, core.times(i), loss, value, fallbackSeeds[i], dt(i), explicitTime(i));
            t += core.times(i);
        }
        suffix();
        core.reference.backward(fallbackSeeds, dt, q, time);
        if (weight != 0)
        {
            double energy;
            core.reference.getEnergyAndEndpointGrad(energy, energyPoints, energyTime);
            value += weight * energy;
            q += weight * energyPoints;
            time += weight * energyTime;
        }
        if constexpr (Total)
            total = time.mean();
        return value;
    }
    template <Sampling Path, bool Total, class Loss>
    double run(int intervals, Loss &loss, Eigen::MatrixXd &q, Eigen::VectorXd &time, double &total,
               double weight, double rate)
    {
        if (!core.ready || intervals < 1 || (Total && !core.uniform))
            throw std::invalid_argument("DirectTrajectory: check generation mode and intervals");
        const int m = core.m;
        dt.setConstant(m, rate);
        explicitTime.setZero(m);
        double value = rate * core.times.sum();
        if (core.fallback)
            return fallback<Total>(intervals, loss, q, time, total, value, weight);
        constexpr bool Jets = Path == Sampling::Jets || Path == Sampling::JoinedJets;
        constexpr bool Joined = Path == Sampling::JoinedJets || Path == Sampling::JoinedDirect;
        if constexpr (Jets)
            jetGrid.reset(intervals);
        else
            prepareGrid(intervals);
        if constexpr (Path == Sampling::Separate)
            materialize<Total>(loss, value);
        if constexpr (!Total)
            core.z.resize(m);
        core.adj.assign(m + P, Row::Zero());
        if (weight != 0)
            energyPoints.resize(m - 1, 3);
        Row previous = Row::Zero();
        double t = 0;
        for (int i = 0; i < m; i++)
        {
            const double h = core.times(i);
            Basis b;
            Local jet, z;
            if (weight != 0 || Jets || Joined)
            {
                basis(i, 0, b);
                for (int r = Jets || Joined ? 0 : 1; r <= P; r++)
                    jet[r] = evaluateNet(i, r, b);
            }
            if (weight != 0)
            {
                Row poly[S];
                double f = 1;
                for (int k = 0; k < S; k++)
                {
                    poly[k] = f * jet[S + k];
                    f *= h / (k + 1);
                }
                value += weight * h * Core::integratedSquare(poly);
                dt(i) += weight * Core::hamiltonianOf(jet.data());
                if (i)
                    energyPoints.row(i - 1) = weight * (S % 2 ? 2. : -2.) * (previous - jet[P]);
                previous = jet[P];
            }
            if constexpr (Jets)
                sampleJets<Total, Joined>(i, t, intervals, loss, b, jet, value, z);
            else
                sample<Total, Path == Sampling::Separate, Joined>(i, t, loss, value, z, b, jet);
            for (int k = 0; k <= P; k++)
            {
                core.adj[i + k] += z[k];
                if constexpr (!Total)
                    core.z[i].row(k) = z[k];
            }
            t += h;
        }
        suffix();
        const auto row = [&](int i, int k) { return rows[i][k]; };
        core.finishAdjoint(q, row);
        if (weight != 0)
            q += energyPoints;
        if constexpr (Total)
            total = (dt.sum() + core.radialGradient() / core.times(0)) / m;
        else
        {
            core.velocities();
            for (int k = 0; k < S; k++)
                core.z[0].row(k) -= core.adj[k];
            for (int i = 0; i < m - 1; i++)
                dt(i) -= core.moveInterface(i, row);
            Row v[S];
            for (int r = 0; r < S; r++)
                v[r] = derivative[r].back();
            core.moveTail(v, dt(m - 1));
            time = dt;
        }
        return value;
    }

  public:
    void generate(const Eigen::MatrixXd &q, const Eigen::MatrixXd &head, const Eigen::MatrixXd &tail,
                  const Eigen::VectorXd &h)
    {
        generateImpl(q, head, tail, h, false);
    }
    void generateUniform(const Eigen::MatrixXd &q, const Eigen::MatrixXd &head, const Eigen::MatrixXd &tail,
                         double total)
    {
        generateImpl(q, head, tail, Eigen::VectorXd::Constant(q.rows() + 1, total / (q.rows() + 1)), true);
    }
    bool usesFallback() const { return core.usesFallback(); }
    // The callback returns L(t,x) and writes all entries of L_x (rows
    // position, velocity, acceleration) and explicit L_t. Additive weights
    // multiply integrated squared s-th derivative and total duration.
    template <Sampling Path = Sampling::Direct, class Loss>
    double evaluate(int intervals, Loss &&loss, Eigen::MatrixXd &dq, Eigen::VectorXd &dh,
                    double energyWeight = 0, double timeWeight = 0)
    {
        double unused = 0;
        return run<Path, false>(intervals, loss, dq, dh, unused, energyWeight, timeWeight);
    }
    template <Sampling Path = Sampling::Direct, class Loss>
    double evaluateUniform(int intervals, Loss &&loss, Eigen::MatrixXd &dq, double &dTotal,
                           double energyWeight = 0, double timeWeight = 0)
    {
        Eigen::VectorXd unused;
        return run<Path, true>(intervals, loss, dq, unused, dTotal, energyWeight, timeWeight);
    }
};
} // namespace nubs
