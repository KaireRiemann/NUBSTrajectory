#pragma once

#include "NUBSTrajectory.hpp"

namespace nubs
{

namespace detail
{
// Both right-hand sides point into the control array, with B valid rows on
// each side. Zero exterior band entries leave those boundary rows unchanged.
template <int B> class CompactBandLU
{
    using Row = Eigen::RowVector3d;
    using Band = std::array<double, 2 * B + 1>;
    int n = 0;
    std::vector<Band> lu;

  public:
    void resize(int count)
    {
        n = count;
        lu.resize(n);
    }
    void setRow(int i, const Band &row) { lu[i] = row; }
    void factor()
    {
        for (int i = 0; i < n; i++)
        {
            auto &row = lu[i];
            if (!(row[B] > 1e-14) || !std::isfinite(row[B]))
                throw std::runtime_error("CompactTrajectory: invalid interior pivot");
            row[B] = 1 / row[B];
            for (int r = 1; r <= B && i + r < n; r++)
            {
                auto &next = lu[i + r];
                const double l = (next[B - r] *= row[B]);
                for (int k = 1; k <= B; k++)
                    next[B - r + k] -= l * row[B + k];
            }
        }
    }
    // Three right-hand sides share each band coefficient.
    void solve(Row *c) const
    {
        for (int i = 0; i < n; i++)
        {
            Row &y = c[i];
            for (int k = 1; k <= B; k++)
                y -= lu[i][B - k] * c[i - k];
        }
        for (int i = n - 1; i >= 0; i--)
        {
            Row &y = c[i];
            for (int k = 1; k <= B; k++)
                y -= lu[i][B + k] * c[i + k];
            y *= lu[i][B];
        }
    }
    void transpose(Row *adj) const
    {
        for (int i = 0; i < n; i++)
        {
            Row &y = adj[i];
            y *= lu[i][B];
            for (int k = 1; k <= B; k++)
                adj[i + k] -= lu[i][B + k] * y;
        }
        for (int i = n - 1; i >= 0; i--)
            for (int k = 1; k <= B; k++)
                adj[i - k] -= lu[i][B - k] * adj[i];
    }
};
} // namespace detail

// A compact, reusable workspace for fixed-order clamped interpolation in 3D.
// Only the M-1 interior rows are factored. All coefficients use local alpha.
template <int S, class Interior = detail::CompactBandLU<S - 1>> class CompactTrajectory
{
    // The direct evaluator shares the clamped solve and physical-time adjoint
    // but never allocates the extraction maps on its normal path.
    template <int, class> friend class DirectTrajectory;
    static_assert(S >= 2 && S <= 4);
    static constexpr int P = 2 * S - 1, B = S - 1;
    using Row = Eigen::RowVector3d;
    using Map = Eigen::Matrix<double, P + 1, P + 1>;
    using Band = std::array<double, P>;
    using Knots = std::array<double, 2 * P + 1>;
    using Shared = Eigen::Matrix<double, P, 3, Eigen::RowMajor>;

  public:
    using PolynomialCoefficients = Eigen::Matrix<double, P + 1, 3>;
    using Blocks = std::vector<PolynomialCoefficients>;

  private:
    int m = 0;
    bool fallback = false, uniform = false, unitMaps = false, ready = false;
    NUBSTrajectoryT<3, S> reference;
    Eigen::VectorXd times, pad;
    Interior interior;
    std::vector<Map> maps;
    Blocks a, z;
    std::vector<Row> c, adj, d, acc;
    std::vector<Shared> velocity;
    std::array<Row, 2 * S> radial;
    double startJet[S][S]{}, endJet[S][S]{};

    // One de Boor split supplies both children. Only keep the current level.
    template <int D, int J> static inline void split(Map &e, const Knots &u, double h)
    {
        constexpr int n = P - D + 1 + J;
        const double inv = 1 / (u[n + D] - u[n]);
        const double l = -u[n] * inv, r = u[n + D] * inv, b = h * inv;
        for (int k = D; k >= 0; --k)
        {
            const double x = k < D ? e(k, n) : 0, y = k ? e(k - 1, n) : 0;
            if constexpr (J == 0)
                e(k, n - 1) = r * x - b * y;
            else
                e(k, n - 1) += r * x - b * y;
            e(k, n) = l * x + b * y;
        }
        if constexpr (J + 1 < D)
            split<D, J + 1>(e, u, h);
        else if constexpr (D < P)
            split<D + 1, 0>(e, u, h);
    }

    // Taylor blossom at the first/last S control windows. With r derivatives
    // the coefficient is elementary_symmetric(r) / falling_factorial(P,r).
    void boundary(const Eigen::MatrixXd &jet, bool tail)
    {
        double (&mat)[S][S] = tail ? endJet : startJet;
        double e[S] = {1}, x = 0;
        for (int j = 0; j < S; j++)
        {
            if (j)
            {
                x += tail ? -pad(P + m - j) : pad(P + j - 1);
                for (int r = j; r > 0; r--)
                    e[r] += x * e[r - 1];
            }
            Row &y = c[tail ? m + P - 1 - j : j];
            Row &dy = radial[tail ? S + j : j];
            y = jet.col(0).transpose();
            dy.setZero();
            mat[j][0] = 1;
            double fac = 1;
            for (int r = 1; r <= j; r++)
            {
                fac *= P + 1 - r;
                mat[j][r] = e[r] / fac;
                const Row v = mat[j][r] * jet.col(r).transpose();
                y += v;
                dy += r * v;
            }
        }
    }

    void assemble()
    {
        maps.resize(m);
        interior.resize(m - 1);
        for (int i = 0; i < m; i++)
        {
            Knots u{};
            for (int j = 1; j <= P; j++)
            {
                u[P + j] = u[P + j - 1] + pad(P + i + j - 1);
                u[P - j] = u[P - j + 1] - pad(P + i - j);
            }
            auto &e = maps[i];
            e(0, P) = 1;
            split<1, 0>(e, u, pad(P + i));
            if (i)
            {
                Band row;
                for (int j = 0; j < P; j++)
                    row[j] = (i + j >= S && i + j < m + B) ? e(0, j) : 0;
                interior.setRow(i - 1, row);
            }
        }
        interior.factor();
    }

    bool prepare(const Eigen::MatrixXd &q, const Eigen::MatrixXd &head, const Eigen::MatrixXd &tail,
                 const Eigen::VectorXd &h, bool shared)
    {
        const int pieces = h.size();
        const bool cachedUnit = ready && unitMaps && pieces == m;
        ready = false;
        if (pieces < 1 || q.rows() != pieces - 1 || q.cols() != 3 || head.rows() != 3 || tail.rows() != 3 ||
            head.cols() < S || tail.cols() < S || !q.allFinite() || !head.leftCols(S).allFinite() ||
            !tail.leftCols(S).allFinite())
            throw std::invalid_argument("CompactTrajectory: invalid states");
        double total = 0, lo = h(0), hi = h(0);
        for (int i = 0; i < pieces; i++)
        {
            if (!(h(i) > 1e-8 && total + h(i) > total && std::isfinite(total + h(i))))
                throw std::invalid_argument("CompactTrajectory: invalid duration");
            total += h(i);
            lo = std::min(lo, h(i));
            hi = std::max(hi, h(i));
        }
        // A uniform mesh also allows reuse when the M time variables remain
        // independent. Only the explicit uniform API may project to one scalar.
        unitMaps = (hi == lo);
        const bool reuse = cachedUnit && unitMaps;
        uniform = shared;
        times = h;
        // Retain the original basis pullback outside the tested moderate range.
        fallback = !shared && (hi / lo > (S == 4 ? 64. : 128.));
        if (fallback)
        {
            Eigen::MatrixXd controls;
            reference.generate(q, head, tail, h, controls);
            m = pieces;
            ready = true;
            return false;
        }
        m = pieces;
        c.resize(m + P);
        pad.setZero(m + 2 * P);
        pad.segment(P, m) = times;
        boundary(head, false);
        boundary(tail, true);
        return reuse;
    }

    template <class Weight> void interpolate(const Eigen::MatrixXd &q, Weight weight)
    {
        for (int i = 1; i < m; i++)
        {
            Row &y = c[i + B];
            y = q.row(i - 1);
            for (int j = 0; i + j < S; j++)
                y -= weight(i, j) * c[i + j];
            for (int j = m + B - i; j < P; j++)
                y -= weight(i, j) * c[i + j];
        }
        interior.solve(c.data() + S);
    }

    void generateImpl(const Eigen::MatrixXd &q, const Eigen::MatrixXd &head, const Eigen::MatrixXd &tail,
                      const Eigen::VectorXd &h, bool shared)
    {
        const bool reuse = prepare(q, head, tail, h, shared);
        if (fallback)
            return;
        if (!reuse)
        {
            // Uniform extraction is invariant under a common time scale. Use
            // the unit mesh even on the initial call for reproducible caching.
            if (unitMaps)
                pad.segment(P, m).setOnes();
            assemble();
            if (unitMaps)
                pad.segment(P, m) = times;
        }
        interpolate(q, [&](int i, int j) { return maps[i](0, j); });
        a.resize(m);
        for (int i = 0; i < m; i++)
        {
            for (int axis = 0; axis < 3; axis++)
            {
                Eigen::Matrix<double, P + 1, 1> local;
                for (int k = 0; k <= P; k++)
                    local(k) = c[i + k](axis);
                a[i].col(axis).noalias() = maps[i] * local;
            }
        }
        ready = true;
    }

    // Each omitted knot r contributes to many overlapping windows. Scan right
    // omissions in descending r and left omissions in ascending r. The running
    // sum for a control j is valid on exactly the interfaces sharing j.
    void velocities()
    {
        velocity.resize(m - 1);
        d.resize(m + P - 1);
        acc.resize(m + P);
        for (int j = 0; j < m + P - 1; j++)
        {
            double width = 0;
            for (int k = 1; k <= P; k++)
                width += pad(j + k);
            d[j] = (c[j + 1] - c[j]) / width; // D_j / P
            acc[j].setZero();
        }
        for (int j = m; j < m + P - 1; j++)
            acc[j] = (j - m + 1) * d[j - 1];
        for (int i = m - 2; i >= 0; i--)
        {
            const int r = P + i + 1;
            Row w = d[i];
            velocity[i].row(0) = (acc[i + 1] += w);
            double den[P], b = 0, aRight = 0;
            for (int k = P - 1; k >= 1; k--)
                den[k] = (b += pad(i + 1 + k));
            for (int k = 1; k < P; k++)
            {
                const int j = i + 1 + k;
                aRight += pad(r + k - 1);
                w = d[j - 1] + (aRight / den[k]) * (d[j - 1] - w);
                velocity[i].row(k) = (acc[j] += w);
            }
        }
        for (int j = 1; j < P; j++)
            acc[j] = (P - j) * d[j];
        for (int i = 0; i < m - 1; i++)
        {
            const int r = P + i;
            acc[r].setZero();
            if (i)
            {
                Row w = d[r - 1];
                acc[r - 1] += w;
                double den[P], b = 0, aLeft = 0;
                for (int k = 0; k < P - 2; k++)
                    den[k] = (b += pad(r + k));
                // j=i+1+k, u_(j+P+1)-u_r includes offsets 0..k+1.
                b += pad(r + P - 2);
                for (int k = P - 3; k >= 0; k--)
                {
                    const int j = i + 1 + k;
                    aLeft += pad(j + 1);
                    const double width = k == P - 3 ? b : den[k + 1];
                    w = d[j] + (aLeft / width) * (d[j] - w);
                    acc[j] += w;
                }
            }
            for (int k = 0; k < P - 1; k++)
                velocity[i].row(k) += acc[i + 1 + k];
        }
    }

    void pull(const Blocks &g, Eigen::MatrixXd &points)
    {
        adj.assign(m + P, Row::Zero());
        z.resize(m);
        for (int i = 0; i < m; i++)
        {
            z[i].noalias() = maps[i].transpose() * g[i];
            for (int j = 0; j <= P; j++)
                adj[i + j] += z[i].row(j);
        }
        finishAdjoint(points, [&](int i, int j) { return maps[i](0, j); });
    }

    template <class Weight> void finishAdjoint(Eigen::MatrixXd &points, Weight weight)
    {
        interior.transpose(adj.data() + S);
        points.resize(m - 1, 3);
        for (int i = 1; i < m; i++)
        {
            const Row &lambda = adj[i + B];
            points.row(i - 1) = lambda;
            for (int j = 0; i + j < S; j++)
                adj[i + j] -= weight(i, j) * lambda;
            for (int j = m + B - i; j < P; j++)
                adj[i + j] -= weight(i, j) * lambda;
        }
    }

    static double hamiltonianOf(const Row *jet)
    {
        double hamiltonian = -jet[S].squaredNorm();
        for (int r = 1; r < S; r++)
            hamiltonian += ((S - r) % 2 ? 2. : -2.) * jet[r].dot(jet[2 * S - r]);
        return hamiltonian;
    }
    static double integratedSquare(const Row *b)
    {
        Row l0 = b[0] + 0.5 * b[1], l1 = 0.5 * b[1], l2 = Row::Zero();
        double integral = 0;
        if constexpr (S >= 3)
        {
            l0 += b[2] / 3.;
            l1 += b[2] * 0.5;
            l2 = b[2] / 6.;
        }
        if constexpr (S == 4)
        {
            l0 += b[3] * 0.25;
            l1 += b[3] * 0.45;
            l2 += b[3] * 0.25;
            integral = b[3].squaredNorm() / 2800.;
        }
        integral += l0.squaredNorm() + l1.squaredNorm() / 3. + l2.squaredNorm() / 5.;
        return integral;
    }

    // z is the per-span covector in the fixed local B-spline basis.
    template <class Weight> double moveInterface(int i, Weight weight)
    {
        double corr = 0;
        for (int k = 0; k < P; k++)
        {
            corr += z[i].row(k + 1).dot(velocity[i].row(k));
            z[i + 1].row(k) += z[i].row(k + 1) - weight(i + 1, k) * adj[i + S];
        }
        return corr;
    }
    void moveTail(const Row *v, double &dt) const
    {
        for (int j = 0; j < S; j++)
        {
            Row vel = v[0];
            for (int r = 1; r <= j; r++)
                vel += endJet[j][r] * v[r];
            dt -= adj[m + P - 1 - j].dot(vel);
        }
    }
    double radialGradient() const
    {
        double result = 0;
        for (int j = 0; j < S; j++)
            result += adj[j].dot(radial[j]) + adj[m + P - 1 - j].dot(radial[S + j]);
        return result;
    }

  public:
    // q has one 3-vector per interior waypoint. Endpoint columns are physical
    // position, velocity, ..., derivative S-1. Generate invalidates old views.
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
    bool usesFallback() const { return ready && fallback; }
    int reducedRows() const { return ready ? m - 1 : 0; }
    const Blocks &normalizedCoefficients() const
    {
        if (!ready)
            throw std::logic_error("CompactTrajectory: generate first");
        return fallback ? reference.normalizedCoefficients() : a;
    }
    // Integrate the normalized s-th derivative in shifted Legendre coordinates.
    // Its degree is S-1, so at most four squared vector norms are needed.
    void getEnergyAndEndpointGrad(double &value, Eigen::MatrixXd &q, Eigen::VectorXd &dt) const
    {
        if (!ready)
            throw std::logic_error("CompactTrajectory: generate first");
        if (fallback)
        {
            reference.getEnergyAndEndpointGrad(value, q, dt);
            return;
        }
        value = 0;
        q.resize(m - 1, 3);
        dt.resize(m);
        Row previous = Row::Zero();
        for (int i = 0; i < m; i++)
        {
            const double inv = 1 / times(i);
            Row jet[P + 1];
            double scale = 1;
            for (int r = 1; r <= P; r++)
            {
                scale *= r * inv;
                jet[r] = scale * a[i].row(r);
            }
            dt(i) = hamiltonianOf(jet);
            if (i)
                q.row(i - 1) = ((S % 2) ? 2. : -2.) * (previous - jet[P]);
            previous = jet[P];
            // Convert y(alpha)=b0+b1 alpha+... to shifted Legendre modes.
            Row b[S];
            double f = 1;
            for (int j = 1; j <= S; j++)
                f *= j * inv;
            for (int k = 0; k < S; k++)
            {
                b[k] = f * a[i].row(S + k);
                f *= double(S + k + 1) / (k + 1);
            }
            value += times(i) * integratedSquare(b);
        }
    }
    // g[i](k,:) is dJ/da_ik. direct is dJ/dh at FIXED normalized a.
    // The two outputs do not include separate getEnergyAndEndpointGrad terms.
    void backward(const Blocks &g, const Eigen::VectorXd &direct, Eigen::MatrixXd &points,
                  Eigen::VectorXd &timesGrad)
    {
        if (!ready || int(g.size()) != m || direct.size() != m)
            throw std::invalid_argument("CompactTrajectory: partial sizes");
        if (fallback)
        {
            reference.backward(g, direct, points, timesGrad);
            return;
        }
        pull(g, points);
        velocities();
        timesGrad = direct;
        for (int j = 0; j < S; j++)
            z[0].row(j) -= adj[j];
        for (int i = 0; i < m; i++)
        {
            double scale = 0;
            for (int k = 1; k <= P; k++)
                scale += k * g[i].row(k).dot(a[i].row(k));
            timesGrad(i) += scale / times(i);
            if (i + 1 < m)
            {
                timesGrad(i) -= moveInterface(i, [&](int r, int k) { return maps[r](0, k); });
            }
        }
        // Tail controls are Taylor blossoms. A moving endpoint changes the
        // clamped r-th derivative by -x^(r+1) dh at fixed local time.
        Row v[S];
        for (int r = 0; r < S; r++)
        {
            v[r].setZero();
            for (int k = P; k > r; --k)
            {
                double factor = 1;
                for (int l = 0; l <= r; l++)
                    factor *= (k - l) / times(m - 1);
                v[r] += factor * a.back().row(k);
            }
        }
        moveTail(v, timesGrad(m - 1));
    }
    void backwardUniform(const Blocks &g, const Eigen::VectorXd &direct, Eigen::MatrixXd &points,
                         double &totalGrad)
    {
        if (!ready || !uniform || int(g.size()) != m || direct.size() != m)
            throw std::invalid_argument("CompactTrajectory: generateUniform and matching partials required");
        pull(g, points);
        totalGrad = (direct.sum() + radialGradient() / times(0)) / m;
    }
};
} // namespace nubs
