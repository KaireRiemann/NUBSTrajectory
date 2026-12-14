#include "NUBSTrajectory.hpp"
#include "tools/optimization_test_cases.hpp"
#include <chrono>
#include <iomanip>
#include <iostream>

// Uses only the pre-existing public API, so this same source can be compiled
// against a baseline checkout. Changing T invalidates the polynomial maps.
template <int S>
void measure(int pieces, int repetitions)
{
    const auto input = nubs_test::makeRandomProblem<3>(S, pieces, 953 + 100 * S + pieces);
    nubs::NUBSTrajectoryT<3, S> trajectory;
    Eigen::MatrixXd controls, points;
    Eigen::VectorXd times, durations = input.durations;
    double value = 0.0;
    trajectory.generate(input.inner_points, input.head_state, input.tail_state, durations, controls);
    trajectory.getEnergyAndGrad(value, points, times);
    for (int mode = 0; mode < 2; ++mode)
    {
        std::vector<double> batches;
        volatile double checksum = 0.0;
        for (int batch = 0; batch < 7; ++batch)
        {
            const auto start = std::chrono::steady_clock::now();
            for (int repeat = 0; repeat < repetitions; ++repeat)
            {
                if (mode)
                {
                    for (int i = 0; i < pieces; ++i)
                        durations(i) = input.durations(i) * (1.0 + 1e-3 * ((repeat + batch + i) % 5));
                    trajectory.generate(input.inner_points, input.head_state, input.tail_state, durations, controls);
                }
                trajectory.getEnergyAndGrad(value, points, times);
                checksum = checksum + value + times(0);
            }
            const double elapsed = std::chrono::duration<double, std::micro>(
                std::chrono::steady_clock::now() - start).count();
            batches.push_back(elapsed / repetitions);
        }
        std::sort(batches.begin(), batches.end());
        std::cout << S << ',' << pieces << ',' << (mode ? "generate_energy_gradient" : "cached_energy_gradient")
                  << ',' << std::setprecision(10) << batches[3] << ',' << checksum << '\n';
    }
}

int main(int argc, char **argv)
{
    const int repetitions = argc > 1 ? std::max(1, std::atoi(argv[1])) : 500;
    std::cout << "order,pieces,operation,median_us,checksum\n";
    for (int n : {8, 32, 64, 256}) { measure<2>(n, repetitions); measure<3>(n, repetitions); measure<4>(n, repetitions); }
}
