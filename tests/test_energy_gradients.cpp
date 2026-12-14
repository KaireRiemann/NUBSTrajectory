#include "tools/test_cases.hpp"
#include "tools/optimization_test_cases.hpp"

int main()
{
    try
    {
        nubs_test::runMincoEnergyGradient3DCase<2>();
        nubs_test::runMincoEnergyGradient3DCase<3>();
        nubs_test::runMincoEnergyGradient3DCase<4>();
        nubs_test::runCenteredGradientCase<2, 2>();
        nubs_test::runCenteredGradientCase<3, 3>();
        nubs_test::runCenteredGradientCase<3, 4>();
        nubs_test::runExternalGradientCase();
    }
    catch (const std::exception &error)
    {
        std::cerr << error.what() << "\n";
        return 1;
    }
}
