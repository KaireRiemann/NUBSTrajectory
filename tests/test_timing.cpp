#include "tools/optimization_test_cases.hpp"

int main()
{
    try
    {
        nubs_test::runFixedRatioTotalDurationCase();
        nubs_test::runUniformTimeCase();
        nubs_test::runSmallDurationRobustnessCase();
    }
    catch (const std::exception &error)
    {
        std::cerr << error.what() << "\n";
        return 1;
    }
}
