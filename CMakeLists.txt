cmake_minimum_required(VERSION 3.10)
project(NUBSTrajectory LANGUAGES CXX)

find_package(Eigen3 REQUIRED)

# A downstream add_subdirectory() only needs the header-only target.
if(CMAKE_SOURCE_DIR STREQUAL PROJECT_SOURCE_DIR)
    set(NUBS_STANDALONE ON)
    include(CTest)
else()
    set(NUBS_STANDALONE OFF)
endif()

option(NUBS_ENABLE_REFERENCE_FD "Enable finite-difference validation paths" ON)
option(NUBS_ENABLE_DENSE_ANALYTIC "Enable dense analytic validation paths" ON)
option(NUBS_ENABLE_BENCHMARKS "Build benchmarks and figure exporters" ${NUBS_STANDALONE})
option(NUBS_STRICT_NUMERICS "Treat test compiler warnings as errors" OFF)

add_library(nubs_trajectory INTERFACE)
add_library(nubs::trajectory ALIAS nubs_trajectory)
target_compile_features(nubs_trajectory INTERFACE cxx_std_17)
target_include_directories(nubs_trajectory INTERFACE ${CMAKE_CURRENT_SOURCE_DIR}/include)
target_link_libraries(nubs_trajectory INTERFACE Eigen3::Eigen)
target_compile_definitions(nubs_trajectory INTERFACE
    $<$<BOOL:${NUBS_ENABLE_REFERENCE_FD}>:NUBS_ENABLE_REFERENCE_FD=1>
    $<$<BOOL:${NUBS_ENABLE_DENSE_ANALYTIC}>:NUBS_ENABLE_DENSE_ANALYTIC=1>
)

if(NUBS_STANDALONE)
    set(CMAKE_EXPORT_COMPILE_COMMANDS ON)
endif()
set(CMAKE_CXX_EXTENSIONS OFF)
set(CMAKE_RUNTIME_OUTPUT_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/bin)

# Fixture headers stay private to tests and benchmark executables.
function(nubs_program target source)
    add_executable(${target} ${source})
    target_link_libraries(${target} PRIVATE nubs::trajectory)
    target_include_directories(${target} PRIVATE ${PROJECT_SOURCE_DIR}/tests/support)
    target_compile_options(${target} PRIVATE -Wall -Wextra -Wpedantic)
endfunction()

function(nubs_check name target)
    if(NUBS_STRICT_NUMERICS)
        target_compile_options(${target} PRIVATE -Werror)
    endif()
    add_test(NAME ${name} COMMAND ${target} ${ARGN})
endfunction()

if(NUBS_STANDALONE AND BUILD_TESTING)
    add_subdirectory(tests)
    add_subdirectory(examples)
endif()

# The complete-gradient benchmark doubles as an independent derivative check.
if(NUBS_ENABLE_BENCHMARKS OR (NUBS_STANDALONE AND BUILD_TESTING))
    add_subdirectory(benchmarks)
endif()
