#include "direct_driver.hpp"

namespace
{
enum class Phase
{
    Generate,
    Evaluate,
    Full
};
template <int S, bool Uniform> void bench(int m, Timing mode, int repeats, bool quick)
{
    using nubs::Sampling;
    const auto d = problem<S>(m, mode, 10);
    DirectEval<S, Uniform, Sampling::Direct> direct(d, mode);
    DirectEval<S, Uniform, Sampling::JoinedDirect> joined(d, mode);
    DirectEval<S, Uniform, Sampling::JoinedJets> shared(d, mode);
    DirectEval<S, Uniform, Sampling::Jets> jets(d, mode);
    DirectEval<S, Uniform, Sampling::Separate> separate(d, mode);
    Evaluator<S, true, Uniform, experiment::BlockTrajectory<S>> block(d, mode);
    Evaluator<S, true, Uniform, nubs::CompactTrajectory<S>> compact(d, mode);
    Evaluator<S, true, Uniform> original(d, mode);
    Evaluator<S, false> minco(d, mode);
    decltype(minco) joinedMinco(d, mode);
    decltype(block) joinedBlock(d, mode);
    joinedMinco.joinKnots = joinedBlock.joinKnots = true;
    std::array<Eigen::MatrixXd, 7> q;
    std::array<Eigen::VectorXd, 7> h;
    for (int j = 0; j < 7; j++)
    {
        q[j] = d.inner_points.array() + 1e-3 * j;
        h[j] = d.durations;
        for (int i = 0; i < m; i++)
            h[j](i) *= 1 + 1e-3 * ((j + (mode == Timing::Nonuniform ? i : 0)) % 7);
    }
    for (int samples : {8, 32})
    {
        if (quick && samples == 32)
            break;
        double worst = 0;
        for (int j = 0; j < 7; j++)
        {
            auto evaluate = [&](auto &e) {
                e.generate(q[j], h[j]);
                e.objective(samples, 1e-3, true, true);
                e.backward();
            };
            evaluate(minco);
            auto check = [&](auto &e) {
                evaluate(e);
                worst = std::max(worst, discrepancy(e, minco));
            };
            check(direct);
            check(joined);
            check(shared);
            check(jets);
            check(separate);
            check(block);
            check(joinedMinco);
            check(joinedBlock);
            check(compact);
            check(original);
            if (worst > 1e-6 || direct.solver.usesFallback() || block.solver.usesFallback())
                throw std::runtime_error("benchmark mismatch");
        }
        for (auto stage : {Phase::Generate, Phase::Evaluate, Phase::Full})
        {
            if (samples == 32 && stage != Phase::Full)
                continue;
            const int calls = stage == Phase::Generate ? repeats * 4 : repeats;
            auto run = [&](auto &e) {
                double sum = 0;
                auto start = std::chrono::steady_clock::now();
                for (int j = 0; j < calls; j++)
                {
                    if (stage != Phase::Evaluate)
                        e.generate(q[j % 7], h[j % 7]);
                    if (stage == Phase::Generate)
                    {
                        if constexpr (std::is_same_v<std::decay_t<decltype(e)>, decltype(original)>)
                            sum += e.solver.normalizedCoefficients()[0](0, 0);
                        // All solvers must finish writing their native representation.
                        asm volatile("" : : "g"(&e) : "memory");
                    }
                    else
                    {
                        e.objective(samples, 1e-3, true, true);
                        e.backward();
                        sum += e.value + e.points(0, 0) + (Uniform ? e.total_gradient : e.gradient(0));
                    }
                }
                auto end = std::chrono::steady_clock::now();
                if (!std::isfinite(sum))
                    throw std::runtime_error("nonfinite checksum");
                return std::chrono::duration<double, std::micro>(end - start).count() / calls;
            };
            std::array<std::array<double, 11>, 11> us;
            for (int trial = 0; trial < 11; trial++)
                for (int j = 0; j < 11; j++)
                {
                    int id = (j + trial) % 11;
                    auto &t = us[id][trial];
                    switch (id)
                    {
                    case 9:
                        t = run(joinedBlock);
                        break;
                    case 10:
                        t = run(joinedMinco);
                        break;
                    case 7:
                        t = run(joined);
                        break;
                    case 8:
                        t = run(shared);
                        break;
                    case 0:
                        t = run(direct);
                        break;
                    case 1:
                        t = run(jets);
                        break;
                    case 2:
                        t = run(separate);
                        break;
                    case 3:
                        t = run(block);
                        break;
                    case 4:
                        t = run(compact);
                        break;
                    case 5:
                        t = run(original);
                        break;
                    case 6:
                        t = run(minco);
                        break;
                    }
                }
            std::cout << S << ',' << m << ',' << name(mode) << ',' << samples << ','
                      << (stage == Phase::Generate   ? "generate"
                          : stage == Phase::Evaluate ? "evaluate"
                                                     : "full")
                      << ',' << calls << ',' << worst;
            for (auto &t : us)
            {
                std::sort(t.begin(), t.end());
                std::cout << ',' << t[5];
            }
            std::cout << '\n';
        }
    }
}
} // namespace
int main(int argc, char **argv)
{
    bool quick = argc > 2;
    std::cout << std::setprecision(10)
              << "s,m,mode,samples,stage,repeats,max_error,direct,jets,separate,block,compact,original,minco,"
                 "joined_direct,joined_jets,joined_block,joined_minco\n";
    for (int m : {64, 8, 32, 256})
    {
        int n = std::max(4, (argc > 1 ? std::atoi(argv[1]) : 24) * 64 / m);
        for (auto mode : {Timing::Nonuniform, Timing::EqualIndependent})
        {
            bench<2, false>(m, mode, n, quick);
            bench<3, false>(m, mode, n, quick);
            bench<4, false>(m, mode, n, quick);
        }
        bench<2, true>(m, Timing::UniformTotal, n, quick);
        bench<3, true>(m, Timing::UniformTotal, n, quick);
        bench<4, true>(m, Timing::UniformTotal, n, quick);
        if (quick)
            break;
    }
}
