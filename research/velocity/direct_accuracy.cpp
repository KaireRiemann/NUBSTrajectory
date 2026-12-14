#include "direct_driver.hpp"
#include "reference_cases.hpp"
namespace
{
template <int S> void test(int ratio, int sample)
{
    std::mt19937 rng(908 + sample);
    auto d = referenceCase<S>(ratio, sample, rng);
    truth::Reference ref(d, S);
    ref.full(8);
    using nubs::Sampling;
    constexpr Timing mode = Timing::Nonuniform;
    DirectEval<S, false, Sampling::Direct> direct(d, mode);
    DirectEval<S, false, Sampling::Jets> jets(d, mode);
    DirectEval<S, false, Sampling::JoinedDirect> joined(d, mode);
    DirectEval<S, false, Sampling::JoinedJets> shared(d, mode);
    Evaluator<S, true, false, experiment::BlockTrajectory<S>> block(d, mode);
    Evaluator<S, true, false, nubs::CompactTrajectory<S>> band(d, mode);
    Evaluator<S, true> original(d, mode);
    Evaluator<S, false> minco(d, mode);
    auto check = [&](auto &e, const char *label, bool fallback) {
        e.objective(8, 1e-3, true, true);
        e.backward();
        Error cost, point, time;
        cost.update(e.value, ref.cost);
        for (int i = 0; i < ref.m; i++)
        {
            time.update(e.gradient(i), ref.gt[i]);
            if (i + 1 < ref.m)
                for (int k = 0; k < 3; k++)
                    point.update(e.points(i, k), ref.q[i][k]);
        }
        std::cout << S << ',' << ratio << ',' << sample << ',' << ref.m << ',' << label << ',' << fallback
                  << ',' << cost.worst << ',' << point.worst << ',' << time.worst << ','
                  << time.peak / time.scale << '\n';
    };
    check(direct, "direct", direct.solver.usesFallback());
    check(jets, "jets", jets.solver.usesFallback());
    check(joined, "joined_direct", joined.solver.usesFallback());
    check(shared, "joined_jets", shared.solver.usesFallback());
    check(block, "block", block.solver.usesFallback());
    check(band, "compact", band.solver.usesFallback());
    check(original, "original", false);
    check(minco, "minco", false);
    block.joinKnots = minco.joinKnots = true;
    check(block, "joined_block", block.solver.usesFallback());
    check(minco, "joined_minco", false);
}
} // namespace
int main()
{
    std::cout << std::setprecision(14) << "s,ratio,case,m,method,fallback,cost,q,t,t_relative_inf\n";
    for (int ratio : {1, 3, 10, 100, 1000})
        for (int j = 0; j < 58; j++)
        {
            test<2>(ratio, j);
            test<3>(ratio, j);
            test<4>(ratio, j);
        }
}
