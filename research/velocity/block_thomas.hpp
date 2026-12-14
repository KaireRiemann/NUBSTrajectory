#pragma once
#include <nubs/compact.hpp>

namespace experiment
{
// Factor the same scalar band as unit block L, block diagonal D, unit block U.
// Store F=L(i,i-1), W=U(i,i+1) and inverses of small Schur complements.
// The last short block is extended with independent unit rows, never by
// reusing the trajectory's known endpoint controls as unknowns.
template <int B> class BlockThomas
{
    static_assert(B >= 1 && B <= 3);
    using Row = Eigen::RowVector3d;
    using Mat = Eigen::Matrix<double, B, B>;
    using Rhs = std::array<Row, B>;
    struct Triple
    {
        Mat lower, diag, upper;
    };
    std::vector<Triple> blocks;
    int n = 0;

    // Each product acts on three contiguous coordinates per scalar row.
    // Keep the distance-three stride, avoiding repacking each RHS into Eigen matrices.
    template <bool Transposed> static inline Row product(const Mat &a, int i, const Row *v)
    {
        Row y = (Transposed ? a(0, i) : a(i, 0)) * v[0];
        for (int k = 1; k < B; k++)
            y += (Transposed ? a(k, i) : a(i, k)) * v[k];
        return y;
    }

    template <bool Adj> void apply(Row *x) const
    {
        if (!n)
            return;
        // A cubic already has one scalar per block. Carry the previous
        // three-vector in registers, with no remainder block.
        if constexpr (B == 1)
        {
            Row prev = x[0];
            for (int i = 1; i < n; ++i)
            {
                const double w = Adj ? blocks[i - 1].upper(0, 0) : blocks[i].lower(0, 0);
                prev = x[i] - w * prev;
                x[i] = prev;
            }
            prev *= blocks[n - 1].diag(0, 0);
            x[n - 1] = prev;
            for (int i = n - 2; i >= 0; --i)
            {
                const double w = Adj ? blocks[i + 1].lower(0, 0) : blocks[i].upper(0, 0);
                prev = blocks[i].diag(0, 0) * x[i] - w * prev;
                x[i] = prev;
            }
            return;
        }
        const int end = int(blocks.size()) - 1;
        // Pad only the final block. No endpoint may be read or overwritten.
        Rhs tail;
        for (int r = 0; r < B; r++)
        {
            if (end * B + r < n)
                tail[r] = x[end * B + r];
            else
                tail[r].setZero();
        }
        for (int i = 1; i <= end; i++)
        {
            Row *curr = i == end ? tail.data() : x + i * B;
            const Row *prev = x + (i - 1) * B;
            const Mat &a = Adj ? blocks[i - 1].upper : blocks[i].lower;
            for (int r = 0; r < B; r++)
                curr[r] -= product<Adj>(a, r, prev);
        }
        Rhs next;
        for (int r = 0; r < B; r++)
        {
            next[r] = product<Adj>(blocks[end].diag, r, tail.data());
            if (end * B + r < n)
                x[end * B + r] = next[r];
        }
        for (int i = end - 1; i >= 0; i--)
        {
            Row *curr = x + i * B;
            const Mat &a = Adj ? blocks[i + 1].lower : blocks[i].upper;
            Rhs sol;
            for (int r = 0; r < B; r++)
                sol[r] = product<Adj>(blocks[i].diag, r, curr) - product<Adj>(a, r, next.data());
            for (int r = 0; r < B; r++)
                curr[r] = sol[r];
            next = sol;
        }
    }

  public:
    void resize(int count)
    {
        n = count;
        blocks.resize((n + B - 1) / B);
        if (n % B)
        {
            auto &t = blocks.back();
            t.lower.setZero();
            t.diag.setIdentity();
            t.upper.setZero();
        }
    }
    void setRow(int i, const std::array<double, 2 * B + 1> &row)
    {
        auto &t = blocks[i / B];
        const int r = i % B;
        for (int k = 0; k < B; k++)
        {
            t.lower(r, k) = k >= r ? row[k - r] : 0;
            t.diag(r, k) = row[B + k - r];
            t.upper(r, k) = k <= r ? row[2 * B + k - r] : 0;
        }
    }
    void factor()
    {
        for (int i = 0; i < int(blocks.size()); i++)
        {
            auto &t = blocks[i];
            if (i)
            {
                const auto &prev = blocks[i - 1];
                t.diag.noalias() -= t.lower * prev.upper;
                t.lower = (t.lower * prev.diag).eval();
            }
            const double determinant = t.diag.determinant();
            if (!(determinant > 0) || !std::isfinite(determinant))
                throw std::runtime_error("invalid Schur complement");
            t.diag = t.diag.inverse().eval();
            if (i + 1 < int(blocks.size()))
                t.upper = (t.diag * t.upper).eval();
        }
    }
    void solve(Row *x) const { apply<false>(x); }
    void transpose(Row *x) const { apply<true>(x); }
};
template <int S> using BlockTrajectory = nubs::CompactTrajectory<S, BlockThomas<S - 1>>;
} // namespace experiment
