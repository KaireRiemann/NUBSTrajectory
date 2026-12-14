#include "direct_driver.hpp"
namespace
{
using nubs::Sampling;

template <int S, Sampling Path, bool Total> double checkPath()
{
    double worst = 0;
    constexpr Timing mode = Total ? Timing::UniformTotal : Timing::Nonuniform;
    for (int m : {1, 2, 6, 9})
    {
        auto d = problem<S>(m, mode, 3.);
        DirectEval<S, Total, Path> eval(d, mode);
        Evaluator<S, true, Total, experiment::BlockTrajectory<S>> ref(d, mode);
        for (int intervals : {1, 8})
            for (double weight : {0., 1e-3})
            {
                eval.objective(intervals, weight, true, true);
                ref.objective(intervals, weight, true, true);
                ref.backward();
                if (discrepancy(eval, ref) > 1e-8)
                    throw std::runtime_error("path discrepancy");
                worst = std::max(worst, finiteDifference(eval, d, intervals, weight, true, true));
            }
    }
    return worst;
}

template <int S> void check()
{
    double fd = 0.;
    auto test = [&](auto p) {
        fd = std::max({fd, checkPath<S, p.value, false>(), checkPath<S, p.value, true>()});
    };
    test(std::integral_constant<Sampling, Sampling::Direct>{});
    test(std::integral_constant<Sampling, Sampling::JoinedDirect>{});
    test(std::integral_constant<Sampling, Sampling::Jets>{});
    test(std::integral_constant<Sampling, Sampling::JoinedJets>{});
    test(std::integral_constant<Sampling, Sampling::Separate>{});
    nubs::DirectTrajectory<S> solver;
    Eigen::MatrixXd q, rq;
    Eigen::VectorXd h, rh;
    double worst = 0;
    int calls = 0;
    auto loss2 = [&](double t, const Eigen::Matrix3d &x, Eigen::Matrix3d &g, double &ft) {
        calls++;
        g.setZero();
        g.row(0) = x.row(2);
        g.row(2) = x.row(0);
        g(1, 1) = std::sin(t);
        ft = x(1, 1) * std::cos(t);
        return x.row(0).dot(x.row(2)) + x(1, 1) * std::sin(t);
    };
    // Keep one workspace across total-time changes, shape changes, a fallback
    // and an independently perturbed mesh that invalidates the cached factor.
    for (int m : {1, 2, 5, 17, 64, 17})
        for (int variant = 0; variant < 6; variant++)
        {
            auto d = nubs_test::makeRandomProblem<3>(S, m, 1357 + 10 * m + variant);
            if (variant < 2 || variant == 5)
                d.durations.setConstant(0.8 + 0.15 * variant);
            if (variant == 4 && m > 1)
                d.durations(0) *= 500;
            const int intervals = variant == 2 ? 7 : 3;
            solver.generate(d.inner_points, d.head_state, d.tail_state, d.durations);
            if (solver.usesFallback() != (variant == 4 && m > 1))
                throw std::runtime_error("wrong guard");
            calls = 0;
            const double v = solver.evaluate(intervals, loss2, q, h);
            if (calls != m * (intervals + 1))
                throw std::runtime_error("direct node count");
            calls = 0;
            const double r = solver.template evaluate<Sampling::JoinedJets>(intervals, loss2, rq, rh);
            if (calls != m * intervals + (solver.usesFallback() ? m : 1))
                throw std::runtime_error("joined node count");
            if (!std::isfinite(v + r))
                throw std::runtime_error("nonfinite objective");
            worst = std::max(
                {worst, scaledError(q, rq), scaledError(h, rh), std::abs(v - r) / std::max(1., std::abs(r))});
            if (worst > 1e-7)
                throw std::runtime_error("sample seed mismatch");
            if (variant == 1)
            {
                double total = 0;
                solver.generateUniform(d.inner_points, d.head_state, d.tail_state, d.durations.sum());
                solver.template evaluateUniform<Sampling::JoinedDirect>(intervals, loss2, rq, total);
                if (!std::isfinite(total) || scaledError(q, rq) > 1e-8 ||
                    std::abs(total - h.mean()) > 1e-8 * std::max(1., std::abs(total)))
                    throw std::runtime_error("total gradient mismatch");
            }
        }
    try
    {
        solver.evaluate(0, loss2, q, h);
        throw std::runtime_error("invalid grid accepted");
    }
    catch (const std::invalid_argument &)
    {
    }
    try
    {
        double t;
        solver.evaluateUniform(1, loss2, q, t);
        throw std::runtime_error("mode mismatch");
    }
    catch (const std::invalid_argument &)
    {
    }
    std::cout << S << ',' << fd << ',' << worst << std::endl;
}
} // namespace
int main()
{
    std::cout << std::setprecision(12) << "s,central_fd,custom_loss" << std::endl;
    check<2>();
    check<3>();
    check<4>();
}
