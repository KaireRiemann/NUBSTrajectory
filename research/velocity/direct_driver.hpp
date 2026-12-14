#pragma once
#include "block_thomas.hpp"
#include "../../src/complete_objective.hpp"
#include <nubs/direct.hpp>

namespace
{
template <int S, bool Uniform, nubs::Sampling Path> struct DirectEval
{
    nubs::DirectTrajectory<S, experiment::BlockThomas<S - 1>> solver;
    Eigen::MatrixXd head, tail, points;
    Eigen::VectorXd gradient;
    Timing mode;
    double value = 0, total_gradient = 0;

    DirectEval(const nubs_test::ProblemData<3> &d, Timing m) : head(d.head_state), tail(d.tail_state), mode(m)
    {
        generate(d.inner_points, d.durations);
    }
    void generate(const Eigen::MatrixXd &q, const Eigen::VectorXd &h)
    {
        if constexpr (Uniform)
            solver.generateUniform(q, head, tail, h.sum());
        else
            solver.generate(q, head, tail, h);
    }
    void objective(int n, double w, bool, bool)
    {
        if constexpr (Uniform)
            value = solver.template evaluateUniform<Path>(n, loss<Eigen::Matrix3d>, points, total_gradient, w,
                                                          0.03);
        else
            value = solver.template evaluate<Path>(n, loss<Eigen::Matrix3d>, points, gradient, w, 0.03);
    }
    void backward() {} // evaluate already returns the gradient
};

template <class A, class B> double discrepancy(const A &x, const B &y)
{
    if (!std::isfinite(x.value) || !std::isfinite(y.value) || !std::isfinite(x.total_gradient) ||
        !std::isfinite(y.total_gradient))
        throw std::runtime_error("nonfinite result");
    return std::max(
        {std::abs(x.value - y.value) / std::max(1., std::abs(y.value)), scaledError(x.points, y.points),
         y.mode == Timing::UniformTotal
             ? std::abs(x.total_gradient - y.total_gradient) / std::max(1., std::abs(y.total_gradient))
             : scaledError(x.gradient, y.gradient)});
}
} // namespace
