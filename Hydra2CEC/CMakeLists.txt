cmake_minimum_required(VERSION 3.16)
project(Hydra2CEC LANGUAGES CXX C)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
    set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()

find_package(OpenMP REQUIRED)

set(KISSAT_ROOT ${CMAKE_CURRENT_SOURCE_DIR}/third_party/kissat-sc24)
set(KISSAT_LIB ${KISSAT_ROOT}/build/libkissat.a)

add_library(hydra2cec_core
    src/Hydra2CEC.cpp
    src/basesolver.cpp
    src/circuit.cpp
    src/eps_engine.cpp
    src/front.cpp
    src/parallel_eps.cpp
    src/parallel_sat.cpp
    src/propagator.cpp
    src/scheduler.cpp
    src/threading.cpp
    src/worker.cpp
    src/utils/aiger.c
    src/utils/bitset.cpp
)

target_include_directories(hydra2cec_core PUBLIC
    ${CMAKE_CURRENT_SOURCE_DIR}/src
    ${KISSAT_ROOT}
)

if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
    target_compile_options(hydra2cec_core PRIVATE -Ofast -march=native -mavx2)
endif()

target_link_libraries(hydra2cec_core PUBLIC
    ${KISSAT_LIB}
    OpenMP::OpenMP_CXX
    pthread
)

add_executable(Hydra2CEC
    src/main.cpp
)

target_link_libraries(Hydra2CEC PRIVATE hydra2cec_core)
