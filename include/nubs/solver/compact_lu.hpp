#pragma once

#include <Eigen/Dense>
#include <array>
#include <cmath>
#include <stdexcept>
#include <vector>

namespace nubs::solver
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
} // namespace nubs::solver

namespace nubs::detail
{
// Preserve the original template argument for downstream specializations.
template <int B> using CompactBandLU = solver::CompactBandLU<B>;
} // namespace nubs::detail
