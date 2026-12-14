set(checks
    test_compact
    test_block_thomas
    test_direct
    test_construction
    test_energy_gradients
    test_timing
    test_reduced_backward
    test_local_vs_full_fd
    test_large_scale_uniform_compare
    test_dual_scalar
    test_timing_stencil
    test_nonuniform_robustness
)
if(NUBS_ENABLE_DENSE_ANALYTIC AND NUBS_ENABLE_REFERENCE_FD)
    list(APPEND checks test_gradient_oracles)
endif()

foreach(check IN LISTS checks)
    nubs_program(${check} ${check}.cpp)
    nubs_check(${check} ${check})
endforeach()
