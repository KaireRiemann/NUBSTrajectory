#include "complete_objective.hpp"

namespace
{
struct Errors { double cost, point_abs, point_scaled, time_abs, time_scaled, total_scaled; };
template <typename N, typename M>
Errors compare(N &nubs, M &minco, int samples, double energy_weight = 1e-3, bool native_energy = true)
{
    nubs.objective(samples, energy_weight, native_energy); nubs.backward();
    minco.objective(samples, energy_weight, native_energy); minco.backward();
    const double cost_error = std::abs(nubs.value - minco.value) / std::max({1.0, std::abs(nubs.value), std::abs(minco.value)});
    Errors e{cost_error, absError(nubs.points, minco.points), scaledError(nubs.points, minco.points),
             absError(nubs.gradient, minco.gradient), scaledError(nubs.gradient, minco.gradient),
             std::abs(nubs.total_gradient - minco.total_gradient) / std::max({1.0, std::abs(nubs.total_gradient), std::abs(minco.total_gradient)})};
    if (!std::isfinite(e.cost) || e.cost > 2e-7 || e.point_scaled > 2e-5 || e.time_scaled > 2e-5 || e.total_scaled > 2e-5)
        throw std::runtime_error("NUBS/MINCO mismatch: cost=" + std::to_string(e.cost) +
            ", point=" + std::to_string(e.point_scaled) + ", time=" + std::to_string(e.time_scaled));
    return e;
}

template <int S, bool Uniform>
void validate(Timing mode)
{
    double worst_nubs = 0, worst_minco = 0;
    for (int pieces : {1, 2, 7})
    {
        auto data = problem<S>(pieces, mode, 10.0);
        Evaluator<S, true, Uniform> nubs(data, mode);
        Evaluator<S, false> minco(data, mode);
        for (double energy_weight : {0.0, 1e-3})
        for (bool native_energy : {false, true})
        {
            compare(nubs, minco, 8, energy_weight, native_energy);
            worst_nubs = std::max(worst_nubs, finiteDifference(nubs, data, 8, energy_weight, native_energy));
            worst_minco = std::max(worst_minco, finiteDifference(minco, data, 8, energy_weight, native_energy));
        }
    }
    std::cout << "FD S=" << S << ' ' << name(mode) << ": nubs=" << worst_nubs << ", minco=" << worst_minco << '\n';
}

template <typename F>
double medianTime(int repeats, F &&function)
{
    std::vector<double> batches;
    volatile double sink = 0;
    for (int batch = 0; batch < 7; ++batch)
    {
        const auto start = std::chrono::steady_clock::now();
        for (int j = 0; j < repeats; ++j) sink = sink + function(j);
        batches.push_back(std::chrono::duration<double, std::micro>(std::chrono::steady_clock::now() - start).count() / repeats);
    }
    (void)sink;
    std::sort(batches.begin(), batches.end());
    return batches[3];
}

template <int S, bool Uniform>
void measure(Timing mode, int pieces, int samples, double ratio, int repeats, std::ostream &out)
{
    const auto data = problem<S>(pieces, mode, ratio);
    Evaluator<S, true, Uniform> nubs(data, mode);
    Evaluator<S, false> minco(data, mode);
    const auto errors = compare(nubs, minco, samples);
    // Validate several changing inputs before timing them, including invalidated caches.
    auto changed_q = data.inner_points;
    auto changed_t = data.durations;
    auto change = [&](int j) {
        changed_q = data.inner_points.array() + 1e-3 * (j % 5);
        for (int i = 0; i < pieces; ++i)
            changed_t(i) = data.durations(i) * (1 + 1e-3 * ((j + (mode == Timing::Nonuniform ? i : 0)) % 5));
    };
    for (int j = 0; j < 3; ++j)
    {
        change(j); nubs.generate(changed_q, changed_t); minco.generate(changed_q, changed_t);
        compare(nubs, minco, samples);
    }
    for (int phase = 0; phase < 3; ++phase)
    {
        nubs.generate(data.inner_points, data.durations); minco.generate(data.inner_points, data.durations);
        compare(nubs, minco, samples); // Warm extraction, lazy uniform LU and allocations.
        auto run = [&](auto &eval) {
            return medianTime(repeats, [&](int j) {
                if (phase == 2) { change(j); eval.generate(changed_q, changed_t); }
                if (phase != 0) eval.objective(samples);
                eval.backward();
                return eval.checksum();
            });
        };
        // Alternate execution order across configurations to reduce ordering bias.
        double nu, mi;
        if ((pieces + samples + S) % 2) { mi = run(minco); nu = run(nubs); }
        else { nu = run(nubs); mi = run(minco); }
        const char *operation = phase == 0 ? "backward" : (phase == 1 ? "objective_backward" : "generate_objective_backward");
        out << S << ',' << pieces << ',' << samples << ',' << name(mode) << ','
            << data.durations.maxCoeff() / data.durations.minCoeff() << ',' << (mode == Timing::UniformTotal ? 1 : pieces)
            << ',' << operation << ',' << repeats << ',' << nu << ',' << mi << ',' << mi / nu
            << ',' << errors.cost << ',' << errors.point_abs << ',' << errors.point_scaled
            << ',' << errors.time_abs << ',' << errors.time_scaled << ',' << errors.total_scaled << '\n';
    }
}

template <int S>
void runOrder(int repeats, std::ostream &out)
{
    for (int pieces : {8, 32, 64, 256})
        for (int samples : {8, 32})
        {
            measure<S, false>(Timing::Nonuniform, pieces, samples, 10, repeats, out);
            measure<S, false>(Timing::EqualIndependent, pieces, samples, 1, repeats, out);
            measure<S, true>(Timing::UniformTotal, pieces, samples, 1, repeats, out);
        }
}
template <int S>
void validateOrder()
{
    validate<S, false>(Timing::Nonuniform);
    validate<S, false>(Timing::EqualIndependent);
    validate<S, true>(Timing::UniformTotal);
}
} // namespace

int main(int argc, char **argv)
{
    try
    {
        if (argc == 2 && std::string(argv[1]) == "--check")
        {
            validateOrder<2>(); validateOrder<3>(); validateOrder<4>();
            return 0;
        }
        const int repeats = argc > 1 ? std::max(1, std::atoi(argv[1])) : 100;
        const std::string path = argc > 2 ? argv[2] : "complete_gradient.csv";
        std::ofstream out(path);
        if (!out) throw std::runtime_error("cannot open " + path);
        out << "order,pieces,sample_intervals,timing,actual_time_ratio,time_variables,operation,repeats,nubs_us,minco_us,minco_over_nubs,cost_scaled_error,point_abs_error,point_scaled_error,time_abs_error,time_scaled_error,total_scaled_error\n" << std::setprecision(17);
        runOrder<2>(repeats, out); runOrder<3>(repeats, out); runOrder<4>(repeats, out);
        std::cout << "Wrote complete-gradient comparison: " << path << '\n';
    }
    catch (const std::exception &e)
    {
        std::cerr << "complete-gradient comparison failed: " << e.what() << '\n';
        return 1;
    }
}
