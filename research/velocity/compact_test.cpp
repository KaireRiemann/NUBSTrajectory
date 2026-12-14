#include <nubs/compact.hpp>
#include "../../src/complete_objective.hpp"
#include <iostream>
template <int S> void check()
{
    nubs::CompactTrajectory<S> compact;
    nubs::NUBSTrajectoryT<3, S> ref;
    double worst = 0;
    for (int j = 0; j < 140; j++)
    {
        int m = 1 + j / 4;
        auto data = nubs_test::makeRandomProblem<3>(S, m, 953 + j);
        auto &t = data.durations;
        if (j % 4 == 3)
            t(0) *= 10000;
        bool uniform = j % 4 < 2;
        const double h = j % 4 ? 1.4 : 0.9;
        if (uniform)
            t.setConstant(h);
        Eigen::MatrixXd controls;
        ref.generate(data.inner_points, data.head_state, data.tail_state, t, controls);
        if (uniform)
            compact.generateUniform(data.inner_points, data.head_state, data.tail_state, h * m);
        else
            compact.generate(data.inner_points, data.head_state, data.tail_state, t);
        if (compact.reducedRows() != m - 1 || compact.usesFallback() != (j % 4 == 3 && m > 1))
            throw std::runtime_error("invalid path selection");
        auto &a = compact.normalizedCoefficients();
        auto &b = ref.normalizedCoefficients();
        auto error = [&](const auto &x, const auto &y, const char *tag) {
            if (!x.size())
                return;
            double e = ((x - y).array().abs() / y.array().abs().max(1.)).maxCoeff();
            if (!x.allFinite() || !y.allFinite() || e > 1e-7)
            {
                std::cerr << S << " " << j << " " << tag << " " << e << "\n"
                          << x.transpose() << "\n"
                          << y.transpose() << std::endl;
                throw std::runtime_error(tag);
            }
            worst = std::max(worst, e);
        };
        for (int i = 0; i < m; i++)
            error(a[i], b[i], "coeff");
        auto g = a;
        for (auto &x : g)
            x.setRandom();
        Eigen::VectorXd direct = Eigen::VectorXd::Random(m), dt, rt;
        Eigen::MatrixXd dq, rq;
        ref.backward(g, direct, rq, rt);
        compact.backward(g, direct, dq, dt);
        error(dq, rq, "point");
        error(dt, rt, "time");
        if (uniform)
        {
            double total;
            compact.backwardUniform(g, direct, dq, total);
            error(dq, rq, "uniform_p");
            if (!std::isfinite(total) || std::abs(total - rt.mean()) > 1e-7 * std::max(1., std::abs(rt.mean())))
                throw std::runtime_error("uniform time");
        }
    }
    auto data = problem<S>(6, Timing::Nonuniform, 3.);
    Eigen::VectorXd bad = data.durations;
    bad(0) = 1e-8;
    try
    {
        compact.generate(data.inner_points, data.head_state, data.tail_state, bad);
        throw std::runtime_error("accepted invalid duration");
    }
    catch (const std::invalid_argument &)
    {
    }
    try
    {
        compact.normalizedCoefficients();
        throw std::runtime_error("stale trajectory");
    }
    catch (const std::logic_error &)
    {
    }
    Evaluator<S, true, false, nubs::CompactTrajectory<S>> independent(data, Timing::Nonuniform);
    auto equal = problem<S>(6, Timing::UniformTotal, 1.);
    Evaluator<S, true, true, nubs::CompactTrajectory<S>> total(equal, Timing::UniformTotal);
    Evaluator<S, false> minco(data, Timing::Nonuniform);
    double fd = 0;
    for (double w : {0., 1e-3})
    {
        fd = std::max({fd, finiteDifference(independent, data, 8, w, true, true),
                       finiteDifference(total, equal, 8, w, true, true),
                       finiteDifference(minco, data, 8, w, true, true)});
    }
    std::cout << "s=" << S << " arbitrary seed error=" << worst << " central FD=" << fd << std::endl;
}
int main()
{
    check<2>();
    check<3>();
    check<4>();
}
