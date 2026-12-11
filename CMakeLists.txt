cmake_minimum_required(VERSION 3.16)

project(PrimeWalk LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

find_package(OpenMP REQUIRED)

add_executable(prime_walk main.cpp)
target_link_libraries(prime_walk PRIVATE OpenMP::OpenMP_CXX)

add_executable(prime_walk_v0 V0/main.cpp)
target_link_libraries(prime_walk_v0 PRIVATE OpenMP::OpenMP_CXX)

add_executable(prime_walk_v1a V1/A/main.cpp)
target_link_libraries(prime_walk_v1a PRIVATE OpenMP::OpenMP_CXX)

add_executable(prime_walk_v1b V1/B/main.cpp)
target_link_libraries(prime_walk_v1b PRIVATE OpenMP::OpenMP_CXX)

include(CTest)

if(BUILD_TESTING)
    find_package(Python3 REQUIRED COMPONENTS Interpreter)

    add_test(
        NAME smoke_tests
        COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/tests/test_smoke.py"
                "$<TARGET_FILE:prime_walk>"
                "$<TARGET_FILE:prime_walk_v0>"
                "$<TARGET_FILE:prime_walk_v1a>"
                "$<TARGET_FILE:prime_walk_v1b>"
    )
endif()
