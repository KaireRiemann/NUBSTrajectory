#include "NUBSTrajectory.hpp"
#include "tools/optimization_test_cases.hpp"
#include <iostream>

template <typename Trajectory>
double sampledObjective(Trajectory &trajectory, Eigen::MatrixXd *gq = nullptr,
                         Eigen::VectorXd *gt = nullptr)
{
    using Coeff = typename Trajectory::PolynomialCoefficients;
    const auto &times = trajectory.getDurations();
    const int M = times.size();
    std::vector<Coeff> partials(M, Coeff::Zero());
    Eigen::VectorXd direct = Eigen::VectorXd::Zero(M);
    double value = 0.0, start = 0.0;
    for (int i = 0; i < M; ++i)
    {
        for (int k = 0; k <= 8; ++k)
        {
            const double alpha = k / 8.0, weight = (k == 0 || k == 8) ? 0.0625 : 0.125;
            const double time = start + alpha * times(i), measure = weight * times(i);
            const Eigen::Vector3d target(std::sin(time), std::cos(0.3 * time), 0.1 * time);
            const Eigen::Vector3d target_rate(std::cos(time), -0.3 * std::sin(0.3 * time), 0.1);
            const Eigen::Vector3d error = trajectory.evaluatePiece(i, alpha) - target;
            const Eigen::Vector3d velocity = trajectory.evaluatePiece(i, alpha, 1);
            const Eigen::Vector3d acceleration = trajectory.evaluatePiece(i, alpha, 2);
            const double local = error.squaredNorm() + 0.1 * velocity.squaredNorm() +
                                 0.005 * acceleration.squaredNorm() + 0.07 * std::sin(time);
            value += measure * local;
            if (!gq) continue;
            trajectory.addSampleGradient(i, alpha, 0, 2.0 * measure * error, partials, direct);
            trajectory.addSampleGradient(i, alpha, 1, 0.2 * measure * velocity, partials, direct);
            trajectory.addSampleGradient(i, alpha, 2, 0.01 * measure * acceleration, partials, direct);
            direct(i) += weight * local;
            // Explicit absolute-time dependence is distinct from changing the
            // local basis. Include the preceding-span prefix in this test.
            const double time_partial = measure * (-2.0 * error.dot(target_rate) + 0.07 * std::cos(time));
            direct.head(i).array() += time_partial;
            direct(i) += alpha * time_partial;
        }
        start += times(i);
    }
    if (gq) trajectory.backward(partials, direct, *gq, *gt);
    return value;
}

template <int S>
void check()
{
    nubs::NUBSTrajectoryT<3, S> trajectory;
    for (const int M : {1, 2, 7})
    {
        auto data = nubs_test::makeRandomProblem<3>(S, M, 251 + 10 * S + M);
        Eigen::MatrixXd controls;
        trajectory.generate(data.inner_points, data.head_state, data.tail_state, data.durations, controls);
        if (trajectory.A.reducedRows() != M - 1 || trajectory.A.lowerBandwidth() != S - 1 ||
            trajectory.A.upperBandwidth() != S - 1)
            throw std::runtime_error("incorrect reduced system dimension or bandwidth");
        nubs::BandedSystem reference;
        reference.create(controls.rows(), S - 1, S - 1);
        for (int i = 0; i < controls.rows(); ++i)
            for (int j = std::max(0, i - S + 1); j <= std::min<int>(controls.rows() - 1, i + S - 1); ++j)
                reference(i, j) = trajectory.A.originalCoefficient(i, j);
        reference.factorizeLU();
        Eigen::MatrixXd seed = Eigen::MatrixXd::Random(controls.rows(), 3), actual = seed, expected = seed;
        trajectory.A.solveAdj(actual); reference.solveAdj(expected);
        nubs_test::requireMatrixNear(actual, expected, 1e-10, 1e-10, "reduced transpose solve");
        actual = seed; expected = seed;
        trajectory.A.solve(actual); reference.solve(expected);
        nubs_test::requireMatrixNear(actual, expected, 1e-10, 1e-10, "reduced primal solve");

        Eigen::MatrixXd gq; Eigen::VectorXd gt;
        sampledObjective(trajectory, &gq, &gt);
        const auto cost = [&](const Eigen::MatrixXd &q, const Eigen::VectorXd &T) {
            trajectory.generate(q, data.head_state, data.tail_state, T, controls);
            return sampledObjective(trajectory);
        };
        for (int j = 0; j < data.inner_points.size(); ++j)
        {
            const double h = 1e-5;
            auto plus = data.inner_points, minus = plus;
            plus.data()[j] += h; minus.data()[j] -= h;
            const double numeric = (cost(plus, data.durations) - cost(minus, data.durations)) / (2 * h);
            nubs_test::requireNear(gq.data()[j], numeric, 2e-5, 2e-6, "sampled waypoint gradient");
        }
        for (int j = 0; j < M; ++j)
        {
            const double h = 1e-5 * data.durations(j);
            auto plus = data.durations, minus = plus;
            plus(j) += h; minus(j) -= h;
            const double numeric = (cost(data.inner_points, plus) - cost(data.inner_points, minus)) / (2 * h);
            nubs_test::requireNear(gt(j), numeric, 3e-5, 3e-6, "sampled duration gradient");
        }
        // Repeated generation and cache invalidation, with unchanged topology.
        trajectory.generate(data.inner_points, data.head_state, data.tail_state, data.durations, controls);
        Eigen::MatrixXd repeat_q; Eigen::VectorXd repeat_t;
        sampledObjective(trajectory, &repeat_q, &repeat_t);
        nubs_test::requireMatrixNear(repeat_q, gq, 1e-11, 1e-11, "cache waypoint repeat");
        nubs_test::requireMatrixNear(repeat_t, gt, 1e-11, 1e-11, "cache time repeat");
    }
    auto data = nubs_test::makeRandomProblem<3>(S, 5, 881 + S);
    nubs::UniformNUBSTrajectoryT<3, S> uniform;
    Eigen::MatrixXd controls, gq; Eigen::VectorXd gt;
    uniform.generateUniform(data.inner_points, data.head_state, data.tail_state, 5.0, controls);
    sampledObjective(uniform, &gq, &gt);
    trajectory.generate(data.inner_points, data.head_state, data.tail_state,
                        Eigen::VectorXd::Ones(5), controls);
    Eigen::MatrixXd expected_q; Eigen::VectorXd expected_t;
    sampledObjective(trajectory, &expected_q, &expected_t);
    nubs_test::requireMatrixNear(gq, expected_q, 1e-9, 1e-9, "uniform generic backward points");
    nubs_test::requireMatrixNear(gt, expected_t, 1e-8, 1e-8, "uniform generic backward times");
    nubs::NUBSTrajectory<3> runtime(S);
    runtime.generate(data.inner_points, data.head_state, data.tail_state,
                     Eigen::VectorXd::Ones(5), controls);
    sampledObjective(runtime, &gq, &gt);
    nubs_test::requireMatrixNear(gq, expected_q, 1e-9, 1e-9, "runtime generic backward points");
    nubs_test::requireMatrixNear(gt, expected_t, 1e-8, 1e-8, "runtime generic backward times");
    // Switching the uniform specialization to nonuniform fixed ratios must not
    // retain its earlier uniform evaluator or factorization.
    uniform.generateWithTotalDuration(data.inner_points, data.head_state, data.tail_state,
                                      data.durations, data.durations.sum(), controls);
    trajectory.generate(data.inner_points, data.head_state, data.tail_state, data.durations, controls);
    sampledObjective(uniform, &gq, &gt);
    sampledObjective(trajectory, &expected_q, &expected_t);
    nubs_test::requireMatrixNear(gq, expected_q, 1e-9, 1e-9, "uniform-to-nonuniform points");
    nubs_test::requireMatrixNear(gt, expected_t, 1e-8, 1e-8, "uniform-to-nonuniform times");
    nubs_test::requireMatrixNear(uniform.evaluate(0.7), trajectory.evaluate(0.7),
                               1e-10, 1e-10, "uniform-to-nonuniform evaluation");
}

int main()
{
    try { check<2>(); check<3>(); check<4>(); }
    catch (const std::exception &error) { std::cerr << error.what() << '\n'; return 1; }
    std::cout << "Reduced systems and general sampled-objective gradients passed.\n";
}
