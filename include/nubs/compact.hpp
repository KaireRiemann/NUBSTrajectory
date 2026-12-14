#pragma once

#include "detail/interpolation_core.hpp"
#include "solver/compact_lu.hpp"
#include "solver/block_thomas.hpp"

namespace nubs
{
// Fixed-order 3D interpolation with normalized local polynomial coefficients.
// The solver policy changes only the factorization and forward/transpose solves.
template <int S, class Interior = solver::CompactBandLU<S - 1>> class CompactTrajectory
{
    using Core = detail::InterpolationCore<S, Interior>;
    static constexpr int P = Core::P;
    using Row = typename Core::Row;
    using Map = Eigen::Matrix<double, P + 1, P + 1>;
    using Knots = std::array<double, 2 * P + 1>;

  public:
    using PolynomialCoefficients = typename Core::PolynomialCoefficients;
    using Blocks = typename Core::Blocks;

  private:
    Core core;
    std::vector<Map> maps;
    Blocks a;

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

    void assemble()
    {
        maps.resize(core.m);
        core.interior.resize(core.m - 1);
        for (int i = 0; i < core.m; i++)
        {
            Knots u{};
            for (int j = 1; j <= P; j++)
            {
                u[P + j] = u[P + j - 1] + core.pad(P + i + j - 1);
                u[P - j] = u[P - j + 1] - core.pad(P + i - j);
            }
            auto &e = maps[i];
            e(0, P) = 1;
            split<1, 0>(e, u, core.pad(P + i));
            if (i)
                core.setInteriorRow(i, [&](int j) { return e(0, j); });
        }
        core.interior.factor();
    }

    void generateImpl(const Eigen::MatrixXd &q, const Eigen::MatrixXd &head, const Eigen::MatrixXd &tail,
                      const Eigen::VectorXd &h, bool shared)
    {
        const bool reuse = core.prepare(q, head, tail, h, shared);
        if (core.fallback)
            return;
        if (!reuse)
        {
            // Uniform extraction is invariant under a common time scale. Use
            // the unit mesh even on the initial call for reproducible caching.
            if (core.unitMaps)
                core.pad.segment(P, core.m).setOnes();
            assemble();
            if (core.unitMaps)
                core.pad.segment(P, core.m) = core.times;
        }
        core.interpolate(q, [&](int i, int j) { return maps[i](0, j); });
        a.resize(core.m);
        for (int i = 0; i < core.m; i++)
        {
            for (int axis = 0; axis < 3; axis++)
            {
                Eigen::Matrix<double, P + 1, 1> local;
                for (int k = 0; k <= P; k++)
                    local(k) = core.c[i + k](axis);
                a[i].col(axis).noalias() = maps[i] * local;
            }
        }
        core.ready = true;
    }

    void pull(const Blocks &g, Eigen::MatrixXd &points)
    {
        core.adj.assign(core.m + P, Row::Zero());
        core.z.resize(core.m);
        for (int i = 0; i < core.m; i++)
        {
            core.z[i].noalias() = maps[i].transpose() * g[i];
            for (int j = 0; j <= P; j++)
                core.adj[i + j] += core.z[i].row(j);
        }
        core.finishAdjoint(points, [&](int i, int j) { return maps[i](0, j); });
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
    bool usesFallback() const { return core.ready && core.fallback; }
    int reducedRows() const { return core.ready ? core.m - 1 : 0; }
    const Blocks &normalizedCoefficients() const
    {
        if (!core.ready)
            throw std::logic_error("CompactTrajectory: generate first");
        return core.fallback ? core.reference.normalizedCoefficients() : a;
    }
    // Integrate the normalized s-th derivative in shifted Legendre coordinates.
    // Its degree is S-1, so at most four squared vector norms are needed.
    void getEnergyAndEndpointGrad(double &value, Eigen::MatrixXd &q, Eigen::VectorXd &dt) const
    {
        if (!core.ready)
            throw std::logic_error("CompactTrajectory: generate first");
        if (core.fallback)
        {
            core.reference.getEnergyAndEndpointGrad(value, q, dt);
            return;
        }
        value = 0;
        q.resize(core.m - 1, 3);
        dt.resize(core.m);
        Row previous = Row::Zero();
        for (int i = 0; i < core.m; i++)
        {
            const double inv = 1 / core.times(i);
            Row jet[P + 1];
            double scale = 1;
            for (int r = 1; r <= P; r++)
            {
                scale *= r * inv;
                jet[r] = scale * a[i].row(r);
            }
            dt(i) = Core::hamiltonianOf(jet);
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
            value += core.times(i) * Core::integratedSquare(b);
        }
    }
    // g[i](k,:) is dJ/da_ik. direct is dJ/dh at FIXED normalized a.
    // The two outputs do not include separate getEnergyAndEndpointGrad terms.
    void backward(const Blocks &g, const Eigen::VectorXd &direct, Eigen::MatrixXd &points,
                  Eigen::VectorXd &timesGrad)
    {
        if (!core.ready || int(g.size()) != core.m || direct.size() != core.m)
            throw std::invalid_argument("CompactTrajectory: partial sizes");
        if (core.fallback)
        {
            core.reference.backward(g, direct, points, timesGrad);
            return;
        }
        pull(g, points);
        core.velocities();
        timesGrad = direct;
        for (int j = 0; j < S; j++)
            core.z[0].row(j) -= core.adj[j];
        for (int i = 0; i < core.m; i++)
        {
            double scale = 0;
            for (int k = 1; k <= P; k++)
                scale += k * g[i].row(k).dot(a[i].row(k));
            timesGrad(i) += scale / core.times(i);
            if (i + 1 < core.m)
            {
                timesGrad(i) -= core.moveInterface(i, [&](int r, int k) { return maps[r](0, k); });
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
                    factor *= (k - l) / core.times(core.m - 1);
                v[r] += factor * a.back().row(k);
            }
        }
        core.moveTail(v, timesGrad(core.m - 1));
    }
    void backwardUniform(const Blocks &g, const Eigen::VectorXd &direct, Eigen::MatrixXd &points,
                         double &totalGrad)
    {
        if (!core.ready || !core.uniform || int(g.size()) != core.m || direct.size() != core.m)
            throw std::invalid_argument("CompactTrajectory: generateUniform and matching partials required");
        pull(g, points);
        totalGrad = (direct.sum() + core.radialGradient() / core.times(0)) / core.m;
    }
};

// One internal scalar row per waypoint, grouped by half-bandwidth S-1.
template <int S> using BlockTrajectory = CompactTrajectory<S, solver::BlockThomas<S - 1>>;
} // namespace nubs
