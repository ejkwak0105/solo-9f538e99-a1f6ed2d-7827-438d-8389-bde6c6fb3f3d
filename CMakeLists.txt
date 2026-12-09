cmake_minimum_required(VERSION 3.16)
project(thermal_batch LANGUAGES CXX C)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_C_EXTENSIONS OFF)

if(NOT CMAKE_BUILD_TYPE)
    set(CMAKE_BUILD_TYPE Release)
endif()

# Core solver library: the link surface for bench programs.
add_library(thermal_batch
    src/thermal_batch.cpp
    src/thermal_correction.cpp
)
add_library(thermalbatch::thermal_batch ALIAS thermal_batch)
target_include_directories(thermal_batch PUBLIC
    ${CMAKE_CURRENT_SOURCE_DIR}/include
)
if(MSVC)
    target_compile_options(thermal_batch PRIVATE /W4)
else()
    target_compile_options(thermal_batch PRIVATE -Wall -Wextra -Wpedantic)
endif()
find_package(Threads REQUIRED)
target_link_libraries(thermal_batch PUBLIC Threads::Threads)

option(THERMAL_BATCH_BUILD_APP "Build the CLI/HTTP trial service" ON)
option(THERMAL_BATCH_BUILD_TESTS "Build the solver test binary" ON)
option(THERMAL_BATCH_BUILD_EXAMPLES "Build linkage examples" ON)

if(THERMAL_BATCH_BUILD_APP)
    add_executable(thermal-batch src/app.cpp)
    target_include_directories(thermal-batch PRIVATE
        ${CMAKE_CURRENT_SOURCE_DIR}/include
        ${CMAKE_CURRENT_SOURCE_DIR}/src
    )
    target_link_libraries(thermal-batch PRIVATE thermal_batch Threads::Threads)
endif()

if(THERMAL_BATCH_BUILD_TESTS)
    enable_testing()
    add_executable(test_solver test/test_solver.cpp)
    target_link_libraries(test_solver PRIVATE thermal_batch)
    add_test(NAME example_and_batch COMMAND test_solver)

    add_executable(test_correction test/test_correction.cpp)
    target_link_libraries(test_correction PRIVATE thermal_batch)
    add_test(NAME thermal_correction COMMAND test_correction)
endif()

if(THERMAL_BATCH_BUILD_EXAMPLES)
    add_executable(bench_link_example examples/link_example.cpp)
    target_link_libraries(bench_link_example PRIVATE thermal_batch)

    add_executable(c_link_example examples/c_link_example.c)
    # The C ABI implementation lives in a C++ static library, so link the
    # C example with the C++ driver to pull in libstdc++/libm.
    set_target_properties(c_link_example PROPERTIES LINKER_LANGUAGE CXX)
    target_link_libraries(c_link_example PRIVATE thermal_batch)

    add_executable(correction_example examples/correction_example.cpp)
    target_link_libraries(correction_example PRIVATE thermal_batch)

    add_executable(correction_c_link examples/correction_c_link.c)
    set_target_properties(correction_c_link PROPERTIES LINKER_LANGUAGE CXX)
    target_link_libraries(correction_c_link PRIVATE thermal_batch)
endif()

install(TARGETS thermal_batch
        ARCHIVE DESTINATION lib
        LIBRARY DESTINATION lib
        RUNTIME DESTINATION bin)
install(FILES
        include/thermal_batch/thermal_batch.hpp
        include/thermal_batch/thermal_batch_c.h
        include/thermal_batch/thermal_correction.hpp
        include/thermal_batch/thermal_correction_c.h
        DESTINATION include/thermal_batch)
if(THERMAL_BATCH_BUILD_APP)
    install(TARGETS thermal-batch RUNTIME DESTINATION bin)
endif()
