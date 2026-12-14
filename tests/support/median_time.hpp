#pragma once

#include <algorithm>
#include <chrono>
#include <vector>

namespace nubs_test
{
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
} // namespace nubs_test
