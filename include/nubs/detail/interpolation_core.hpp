#pragma once

#include "nubs/trajectory.hpp"

namespace nubs::detail
{
// Both evaluation paths supply the local interpolation weights. This workspace
// owns the controls, time mesh, cached factors and interface adjoint, but no
// polynomial extraction maps or sampling grid.
template <int S, class Interior> struct InterpolationCore
{
    static_assert(S >= 2 && S <= 4);
    static constexpr int P = 2 * S - 1, B = S - 1;
    using Row = Eigen::RowVector3d;
    using Shared = Eigen::Matrix<double, P, 3, Eigen::RowMajor>;
    using PolynomialCoefficients = Eigen::Matrix<double, P + 1, 3>;
    using Blocks = std::vector<PolynomialCoefficients>;

    int m = 0;
    bool fallback = false, uniform = false, unitMaps = false, ready = false;
    NUBSTrajectoryT<3, S> reference;
    Eigen::VectorXd times, pad;
    Interior interior;
    Blocks z;
    std::vector<Row> c, adj, d, acc;
    std::vector<Shared> velocity;
    std::array<Row, 2 * S> radial;
    double startJet[S][S]{}, endJet[S][S]{};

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

    // The first and last S controls are known. Only the M-1 interior
    // columns enter the factorization. Boundary weights go into the RHS.
    template <class Weight> void setInteriorRow(int i, Weight weight)
    {
        std::array<double, P> band;
        for (int j = 0; j < P; ++j)
            band[j] = (i + j >= S && i + j < m + B) ? weight(j) : 0;
        interior.setRow(i - 1, band);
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

};
} // namespace nubs::detail
