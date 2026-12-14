#pragma once
#include <Eigen/Dense>
#include <cmath>
#include <stdexcept>
#include <vector>

namespace nubs
{
// Trapezoid rule on normalized spans. The callback returns L(t,x), writes
// dL/dx (rows p,v,a) and the explicit partial dL/dt at fixed x.
template <int S> class PvaGrid
{
    static constexpr int K = 2 * S;
    using Block = Eigen::Matrix<double, K, 3>;
    struct Node
    {
        Block basis;
        double alpha, weight;
    };
    std::vector<Node> nodes;

  public:
    void reset(int intervals)
    {
        if (intervals < 1)
            throw std::invalid_argument("PvaGrid: positive interval count required");
        if (nodes.size() == std::size_t(intervals) + 1)
            return;
        nodes.resize(std::size_t(intervals) + 1);
        for (int j = 0; j <= intervals; j++)
        {
            auto &n = nodes[j];
            n.alpha = double(j) / intervals;
            n.weight = (j == 0 || j == intervals ? 0.5 : 1.) / intervals;
            n.basis.setZero();
            double b = 1;
            for (int k = 0; k < K; k++, b *= n.alpha)
            {
                n.basis(k, 0) = b;
                if (k + 1 < K)
                    n.basis(k + 1, 1) = (k + 1) * b;
                if (k + 2 < K)
                    n.basis(k + 2, 2) = (k + 1) * (k + 2) * b;
            }
        }
    }
    // Adds to all outputs. dh holds the partial at fixed start and normalized
    // coefficients. Sum dstart over later spans to account for absolute time.
    template <class Loss>
    void accumulate(const Block &a, double start, double h, Loss loss, double &value, Block &da, double &dh,
                    double &dstart, bool skipStart = false, bool skipEnd = false) const
    {
        if (nodes.empty() || !(h > 0) || !std::isfinite(h))
            throw std::invalid_argument("PvaGrid: call reset and supply a positive duration");
        const double inv = 1 / h, inv2 = inv * inv;
        const std::size_t end = nodes.size() - int(skipEnd);
        for (std::size_t j = int(skipStart); j < end; j++)
        {
            const auto &n = nodes[j];
            Eigen::Matrix3d x = n.basis.transpose() * a, g;
            x.row(1) *= inv;
            x.row(2) *= inv2;
            double ft;
            const double local = loss(start + n.alpha * h, x, g, ft);
            const double measure = n.weight * h;
            value += measure * local;
            ft *= measure;
            dstart += ft;
            dh += n.weight * (local - g.row(1).dot(x.row(1)) - 2 * g.row(2).dot(x.row(2))) + n.alpha * ft;
            g.row(0) *= measure;
            g.row(1) *= n.weight;
            g.row(2) *= n.weight * inv;
            da.noalias() += n.basis * g;
        }
    }
};
} // namespace nubs
