#ifndef NUBS_CLAMPED_SYSTEM_HPP
#define NUBS_CLAMPED_SYSTEM_HPP

#include "banded_system.hpp"

namespace nubs
{

// Boundary rows contain no interior controls. Eliminate the two triangular
// boundary blocks and factor only the M-1 interior interpolation equations.
// The full, unfactored band remains available for diagnostics and reference APIs.
class ClampedSystem : public BandedSystem
{
    struct Coupling { int row; int column; double value; };
    BandedSystem interior_;
    std::vector<Coupling> boundary_couplings_;
    int boundary_size_ = 0;
    FactorizationStats stats_;

public:
    void factorizeLU()
    {
        boundary_size_ = 0;
        BandedSystem::factorizeLU();
        stats_ = BandedSystem::factorizationStats();
    }

    void factorizeClamped(const int boundary_size)
    {
        if (boundary_size <= 0 || rows() < 2 * boundary_size)
            throw std::invalid_argument("ClampedSystem: invalid boundary size");
        boundary_size_ = boundary_size;
        const int n = rows() - 2 * boundary_size;
        interior_.create(n, boundary_size - 1, boundary_size - 1);
        boundary_couplings_.clear();
        for (int i = boundary_size; i < rows() - boundary_size; ++i)
        {
            for (int j = std::max(0, i - lowerBandwidth());
                 j <= std::min(rows() - 1, i + upperBandwidth()); ++j)
            {
                const double value = (*this)(i, j);
                if (j >= boundary_size && j < rows() - boundary_size)
                    interior_(i - boundary_size, j - boundary_size) = value;
                else if (value != 0.0)
                    boundary_couplings_.push_back({i, j, value});
            }
        }
        interior_.factorizeLU();
        stats_ = interior_.factorizationStats();
        for (int i = 0; i < rows(); ++i)
        {
            if (i >= boundary_size && i < rows() - boundary_size) continue;
            const double pivot = std::abs((*this)(i, i));
            stats_.minimum_abs_pivot = std::min(stats_.minimum_abs_pivot, pivot);
            if (!std::isfinite(pivot) || pivot == 0.0)
                throw std::runtime_error("ClampedSystem: invalid boundary pivot");
        }
    }

    int reducedRows() const { return boundary_size_ ? interior_.rows() : rows(); }
    const BandedSystem &reducedSystem() const { return interior_; }
    const FactorizationStats &factorizationStats() const { return stats_; }

    template <typename Matrix>
    void solve(Matrix &b) const
    {
        if (!boundary_size_) { BandedSystem::solve(b); return; }
        const int s = boundary_size_, n = rows();
        for (int i = 0; i < s; ++i)
        {
            for (int j = 0; j < i; ++j) b.row(i) -= (*this)(i, j) * b.row(j);
            b.row(i) /= (*this)(i, i);
        }
        for (int i = n - 1; i >= n - s; --i)
        {
            for (int j = i + 1; j < n; ++j) b.row(i) -= (*this)(i, j) * b.row(j);
            b.row(i) /= (*this)(i, i);
        }
        for (const auto &entry : boundary_couplings_)
            b.row(entry.row) -= entry.value * b.row(entry.column);
        auto inner = b.middleRows(s, n - 2 * s);
        interior_.solve(inner);
    }

    template <typename Matrix>
    void solveAdj(Matrix &b) const
    {
        if (!boundary_size_) { BandedSystem::solveAdj(b); return; }
        const int s = boundary_size_, n = rows();
        auto inner = b.middleRows(s, n - 2 * s);
        interior_.solveAdj(inner);
        // This is also the pullback through time-dependent boundary controls.
        for (const auto &entry : boundary_couplings_)
            b.row(entry.column) -= entry.value * b.row(entry.row);
        for (int i = s - 1; i >= 0; --i)
        {
            for (int j = i + 1; j < s; ++j) b.row(i) -= (*this)(j, i) * b.row(j);
            b.row(i) /= (*this)(i, i);
        }
        for (int i = n - s; i < n; ++i)
        {
            for (int j = n - s; j < i; ++j) b.row(i) -= (*this)(j, i) * b.row(j);
            b.row(i) /= (*this)(i, i);
        }
    }
};
}
#endif
