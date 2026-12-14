#include "tools/test_cases.hpp"
#include "tools/optimization_test_cases.hpp"

int main()
{
    try
    {
        nubs_test::runBasicConstructionCase<2, 2>();
        nubs_test::runBasicConstructionCase<3, 3>();
        nubs_test::runBasicConstructionCase<3, 4>();
        nubs_test::runMincoComparison3DCase<2>();
        nubs_test::runMincoComparison3DCase<3>();
        nubs_test::runMincoComparison3DCase<4>();
        nubs_test::runBoundaryGridCase();
        nubs_test::runGenericSpecializedEquivalenceCase();
    }
    catch (const std::exception &error)
    {
        std::cerr << error.what() << "\n";
        return 1;
    }
}
