# Compile examples exactly as downstream consumers, without the test fixtures.
add_executable(test_usage_example basic_usage.cpp)
add_executable(example_block_trajectory block_trajectory.cpp)
foreach(example IN ITEMS test_usage_example example_block_trajectory)
    target_link_libraries(${example} PRIVATE nubs::trajectory)
    target_compile_options(${example} PRIVATE -Wall -Wextra -Wpedantic)
    nubs_check(${example} ${example})
endforeach()
