nubs_program(compare_complete_gradient bench_complete_gradient.cpp)
if(NUBS_STANDALONE AND BUILD_TESTING)
    nubs_check(test_complete_gradient compare_complete_gradient --check)
endif()

if(NUBS_ENABLE_BENCHMARKS)
    foreach(bench IN ITEMS
            bench_iteration
            bench_large_scale_construction
            bench_nonuniform_construction
            bench_energy_gradient_validation
            bench_nonuniform_robustness
            bench_gradient_propagation
            bench_compact
            bench_block_thomas
            bench_direct
            export_equivalence_figure_data)
        nubs_program(${bench} ${bench}.cpp)
    endforeach()
endif()
