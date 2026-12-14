#include "complete_objective.hpp"
#include <nubs/compact.hpp>

namespace
{
enum Stage
{
    Generate,
    Backward,
    Full,
    Grid
};
constexpr const char *stageName[] = {"generate", "backward", "full", "grid"};

template <int S, bool Uniform> void bench(int m, int samples, int repeats, Timing mode)
{
    const auto data = problem<S>(m, mode, 10);
    Evaluator<S, true, Uniform, nubs::CompactTrajectory<S>> compact(data, mode);
    Evaluator<S, true, Uniform> original(data, mode);
    Evaluator<S, false> minco(data, mode);
    std::array<Eigen::MatrixXd, 7> q;
    std::array<Eigen::VectorXd, 7> h;
    double ep = 0, et = 0, ec = 0;
    for (int j = 0; j < 7; j++)
    {
        q[j] = data.inner_points.array() + 1e-3 * j;
        h[j] = data.durations;
        for (int i = 0; i < m; i++)
            h[j](i) *= 1 + 1e-3 * ((j + (mode == Timing::Nonuniform ? i : 0)) % 7);
        minco.generate(q[j], h[j]);
        minco.objective(samples);
        minco.backward();
        const auto refPoints = minco.points;
        const auto refTime = minco.gradient;
        const double refTotal = minco.total_gradient, refCost = minco.value;
        auto validate = [&](auto &e) {
            e.generate(q[j], h[j]);
            for (bool cached : {false, true})
            {
                e.objective(samples, 1e-3, true, cached);
                e.backward();
                ep = std::max(ep, scaledError(e.points, refPoints));
                if constexpr (Uniform)
                    et = std::max(et, std::abs(e.total_gradient - refTotal) / std::max(1., std::abs(refTotal)));
                else
                    et = std::max(et, scaledError(e.gradient, refTime));
                ec = std::max(ec, std::abs(e.value - refCost) / std::max(1., std::abs(refCost)));
                if (!std::isfinite(e.checksum()) || !std::isfinite(minco.checksum()) || ep > 2e-5 ||
                    et > 2e-5 || ec > 2e-7)
                    throw std::runtime_error("mismatched full gradient");
            }
        };
        validate(compact);
        validate(original);
        validate(minco);
    }
    for (auto stage : {Backward, Generate, Full, Grid})
    {
        if (samples != 8 && stage < Full)
            continue;
        std::array<std::array<double, 9>, 3> times;
        auto run = [&](auto &e) {
            using Clock = std::chrono::steady_clock;
            const auto t = Clock::now();
            double sum = 0;
            for (int j = 0; j < repeats; j++)
            {
                if (stage != Backward)
                    e.generate(q[j % 7], h[j % 7]);
                if (stage == Generate)
                {
                    if constexpr (std::is_same_v<std::decay_t<decltype(e)>, decltype(minco)>)
                        sum += e.solver.getCoeffs()(S * m, 0);
                    else
                        sum += e.solver.normalizedCoefficients()[m / 2](0, 0);
                    continue;
                }
                if (stage >= Full)
                    e.objective(samples, 1e-3, true, stage == Grid);
                e.backward();
                sum += e.value + e.points(0, 0) + (Uniform ? e.total_gradient : e.gradient(0));
            }
            const double us = std::chrono::duration<double, std::micro>(Clock::now() - t).count() / repeats;
            if (!std::isfinite(sum))
                throw std::runtime_error("nonfinite checksum");
            return us;
        };
        for (int trial = 0; trial < 9; trial++)
            for (int i = 0; i < 3; i++)
            {
                const int id = (i + trial) % 3;
                times[id][trial] = id == 0 ? run(compact) : id == 1 ? run(minco) : run(original);
            }
        for (auto &t : times)
            std::sort(t.begin(), t.end());
        std::cout << S << ',' << m << ',' << name(mode) << ',' << samples << ',' << stageName[stage] << ','
                  << repeats << ',' << times[0][4] << ',' << times[1][4] << ',' << times[2][4] << ','
                  << times[1][4] / times[0][4] << ',' << times[2][4] / times[0][4] << ',' << ec << ',' << ep
                  << ',' << et << '\n';
    }
}
} // namespace
int main(int argc, char **argv)
{
    std::cout
        << std::setprecision(9)
        << "s,m,mode,samples,stage,repeats,compact_us,minco_us,nubs_us,vs_minco,vs_nubs,cost_err,q_err,t_err\n";
    for (int m : {64, 8, 32, 256})
        for (int k : {8, 32})
        {
            int n = std::max(7, (argc > 1 ? std::atoi(argv[1]) : 50) * 64 / m);
            for (auto mode : {Timing::Nonuniform, Timing::EqualIndependent})
            {
                bench<2, false>(m, k, n, mode);
                bench<3, false>(m, k, n, mode);
                bench<4, false>(m, k, n, mode);
            }
            bench<2, true>(m, k, n, Timing::UniformTotal);
            bench<3, true>(m, k, n, Timing::UniformTotal);
            bench<4, true>(m, k, n, Timing::UniformTotal);
            if (argc > 2)
                return 0;
        }
}
