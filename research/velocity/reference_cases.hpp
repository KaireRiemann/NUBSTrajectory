#pragma once
#include "reference.hpp"
#include "tools/optimization_test_cases.hpp"
struct Error
{
    double worst = 0.0, peak = 0.0, scale = 1.0;
    void update(double val, const truth::R &exact)
    {
        if (!std::isfinite(val))
            throw std::runtime_error("nonfinite trajectory result");
        double ref = static_cast<double>(exact), diff = static_cast<double>(abs(truth::R(val) - exact));
        worst = std::max(worst, diff / std::max(1., std::abs(ref)));
        peak = std::max(peak, diff);
        scale = std::max(scale, std::abs(ref));
    }
};
template <int S> auto referenceCase(int ratio, int sample, std::mt19937 &rng)
{
    std::uniform_real_distribution<double> u(0, 1);
    const int m = sample < 2 ? sample + 1 : 6 + (sample < 22 ? sample % 6 : (sample - 22) / 6 % 6);
    auto data = nubs_test::makeRandomProblem<3>(S, m, 8881 + sample);
    for (int i = 0; i < m; i++)
    {
        double x = (sample % 4 == 0 ? double(i % 2) : sample % 4 == 1 ? double(1 - i % 2) : u(rng));
        if (sample >= 22)
        {
            switch ((sample - 22) % 6)
            {
            case 0:
                x = double(i == m / 2);
                break;
            case 1:
                x = double(i != m / 2);
                break;
            case 2:
                x = double(i >= m / 2);
                break;
            case 3:
                x = double(i < m / 2);
                break;
            case 4:
                x = double((i / 2) % 2);
                break;
            case 5:
                x = double((i / 3) % 2);
                break;
            }
        }
        data.durations(i) = std::pow(ratio, x - 0.5);
    }
    return data;
}
