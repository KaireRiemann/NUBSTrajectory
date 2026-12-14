#include "block_thomas.hpp"
#include "complete_objective.hpp"

namespace
{
template <class F> double batch(F fn, int repeats)
{
    double sum = 0;
    auto t = std::chrono::steady_clock::now();
    for (int i = 0; i < repeats; i++)
        sum += fn(i);
    const double us =
        std::chrono::duration<double, std::micro>(std::chrono::steady_clock::now() - t).count() / repeats;
    if (!std::isfinite(sum))
        throw std::runtime_error("checksum");
    return us;
}
template <class L, class R>
void measure(int s, int m, Timing mode, const char *stage, int repeats, L left, R right)
{
    std::array<double, 10> a, b;
    for (int i = 0; i < 10; i++)
    {
        if (i % 2)
        {
            b[i] = batch(right, repeats);
            a[i] = batch(left, repeats);
        }
        else
        {
            a[i] = batch(left, repeats);
            b[i] = batch(right, repeats);
        }
    }
    std::sort(a.begin(), a.end());
    std::sort(b.begin(), b.end());
    const double lu = (a[4] + a[5]) / 2, block = (b[4] + b[5]) / 2;
    std::cout << s << ',' << m << ',' << name(mode) << ',' << stage << ',' << repeats << ',' << lu << ','
              << block << ',' << lu / block << '\n';
}

// Use the actual unfactored interpolation rows from the original NUBS library.
// Count the same copy of the three RHS columns for both in-place methods.
template <int S> void kernel(int m, Timing mode, int reps)
{
    constexpr int B = S - 1;
    const int n = m - 1;
    const auto d = problem<S>(m, mode, 10);
    nubs::NUBSTrajectoryT<3, S> old;
    Eigen::MatrixXd c;
    old.generate(d.inner_points, d.head_state, d.tail_state, d.durations, c);
    auto &a = old.A.reducedSystem();
    std::vector<std::array<double, 2 * B + 1>> rows(n);
    for (int i = 0; i < n; i++)
        for (int k = -B; k <= B; k++)
            rows[i][k + B] = a.originalCoefficient(i, i + k);
    using Row = Eigen::RowVector3d;
    std::vector<Row> x(n + 2 * B, Row::Zero()), rhs(n);
    for (auto &r : rhs)
        r.setRandom();
    auto apply = [&](auto &solver, int step, int j) {
        if (step == 0)
        {
            solver.resize(n);
            for (int i = 0; i < n; i++)
                solver.setRow(i, rows[i]);
            solver.factor();
        }
        Row *y = x.data() + B;
        std::copy(rhs.begin(), rhs.end(), y);
        if (step == 2)
            solver.transpose(y);
        else
            solver.solve(y);
        return y[j % n](0);
    };
    nubs::detail::CompactBandLU<B> lu;
    experiment::BlockThomas<B> block;
    apply(lu, 0, 0);
    apply(block, 0, 0);
    const char *stages[] = {"pack_factor_solve", "solve", "transpose"};
    for (int k = 0; k < 3; k++)
        measure(
            S, m, mode, stages[k], reps * 8, [&](int j) { return apply(lu, k, j); },
            [&](int j) { return apply(block, k, j); });
}

template <int S, bool Uniform> void compare(int m, Timing mode, int reps)
{
    const auto d = problem<S>(m, mode, 10);
    Evaluator<S, true, Uniform, nubs::CompactTrajectory<S>> lu(d, mode);
    Evaluator<S, true, Uniform, experiment::BlockTrajectory<S>> block(d, mode);
    std::array<Eigen::MatrixXd, 7> q;
    std::array<Eigen::VectorXd, 7> h;
    for (int j = 0; j < 7; j++)
    {
        q[j] = d.inner_points.array() + 1e-3 * j;
        h[j] = d.durations;
        for (int i = 0; i < m; i++)
            h[j](i) *= 1 + 1e-3 * ((j + (mode == Timing::Nonuniform ? i : 0)) % 7);
    }
    const char *stages[] = {"generate", "backward", "grid8", "grid32"};
    for (int k = 0; k < 4; k++)
    {
        const int samples = k == 3 ? 32 : 8;
        for (int j = 0; j < 7; j++)
        {
            auto validate = [&](auto &e) {
                e.generate(q[j], h[j]);
                e.objective(samples, 1e-3, true, true);
                e.backward();
                if (e.solver.usesFallback() || !std::isfinite(e.checksum()))
                    throw std::runtime_error("invalid benchmark");
            };
            validate(lu);
            validate(block);
            const double t = Uniform ? std::abs(lu.total_gradient - block.total_gradient) /
                                           std::max(1., std::abs(lu.total_gradient))
                                     : scaledError(lu.gradient, block.gradient);
            if (t > 1e-7 || scaledError(lu.points, block.points) > 1e-7 ||
                std::abs(lu.value - block.value) > 1e-9 * std::max(1., std::abs(lu.value)))
                throw std::runtime_error("gradient mismatch");
        }
        auto run = [&](auto &e, int j) {
            if (k != 1)
                e.generate(q[j % 7], h[j % 7]);
            if (k == 0)
                return e.solver.normalizedCoefficients()[m / 2](1, 0);
            if (k >= 2)
                e.objective(samples, 1e-3, true, true);
            e.backward();
            return e.value + e.points(0, 0) + (Uniform ? e.total_gradient : e.gradient(0));
        };
        measure(
            S, m, mode, stages[k], k < 2 ? reps * 3 : reps, [&](int j) { return run(lu, j); },
            [&](int j) { return run(block, j); });
    }
}
template <int S> void test(int m, int repeats)
{
    for (auto mode : {Timing::Nonuniform, Timing::EqualIndependent})
    {
        kernel<S>(m, mode, repeats);
        compare<S, false>(m, mode, repeats);
    }
    compare<S, true>(m, Timing::UniformTotal, repeats);
}
} // namespace
int main(int argc, char **argv)
{
    std::cout << std::setprecision(10) << "s,m,mode,stage,repeats,band_us,block_us,band_over_block\n";
    for (int m : {64, 8, 32, 65, 256})
    {
        int n = std::max(8, (argc > 1 ? std::atoi(argv[1]) : 48) * 64 / m);
        test<2>(m, n);
        test<3>(m, n);
        test<4>(m, n);
        if (argc > 2)
            break;
    }
}
