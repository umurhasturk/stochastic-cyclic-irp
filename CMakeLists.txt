cmake_minimum_required(VERSION 3.20)
project(stochastic_cyclic_irp VERSION 1.0.0 LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

# ------------------------------------------------------------------------------
# Build options
# ------------------------------------------------------------------------------
option(SCIRP_BUILD_TESTS "Build CTest smoke tests" ON)

# Helper to apply strict warnings to project targets (not third-party headers).
function(scirp_set_warnings target_name)
    if(MSVC)
        target_compile_options(${target_name} PRIVATE /W4 /permissive-)
    else()
        target_compile_options(${target_name} PRIVATE -Wall -Wextra -Wpedantic)
    endif()
endfunction()

# ------------------------------------------------------------------------------
# Gurobi discovery (required)
# ------------------------------------------------------------------------------
if(DEFINED ENV{GUROBI_HOME} AND NOT DEFINED GUROBI_HOME)
    set(GUROBI_HOME "$ENV{GUROBI_HOME}")
endif()

find_path(GUROBI_INCLUDE_DIR
    NAMES gurobi_c++.h
    HINTS
        ${GUROBI_HOME}/include
        $ENV{GUROBI_HOME}/include
)

find_library(GUROBI_CXX_LIBRARY
    NAMES gurobi_c++ gurobi_g++8.5 gurobi_g++11.3
    HINTS
        ${GUROBI_HOME}/lib
        $ENV{GUROBI_HOME}/lib
)

find_library(GUROBI_C_LIBRARY
    NAMES gurobi120 gurobi110 gurobi100 gurobi95
    HINTS
        ${GUROBI_HOME}/lib
        $ENV{GUROBI_HOME}/lib
)

if(NOT GUROBI_INCLUDE_DIR OR NOT GUROBI_CXX_LIBRARY OR NOT GUROBI_C_LIBRARY)
    message(FATAL_ERROR
        "Gurobi was not found. "
        "Set GUROBI_HOME (or pass -DGUROBI_HOME=/path/to/gurobi)."
    )
endif()

message(STATUS "Gurobi include: ${GUROBI_INCLUDE_DIR}")
message(STATUS "Gurobi C++ lib: ${GUROBI_CXX_LIBRARY}")
message(STATUS "Gurobi C lib:   ${GUROBI_C_LIBRARY}")

# ------------------------------------------------------------------------------
# Core library + Producer MDP Value Iteration & Simulation
# ------------------------------------------------------------------------------
add_library(scirp_core STATIC
    src/core/instance.cpp
    src/core/schedules.cpp
    src/core/column_generator.cpp
    src/core/io_utils.cpp
    src/solvers/producer_mdp.cpp
)
target_include_directories(scirp_core
    PUBLIC
        ${CMAKE_CURRENT_SOURCE_DIR}/include
)
scirp_set_warnings(scirp_core)

# ------------------------------------------------------------------------------
# Gurobi-backed Set-Partitioning Solvers
# ------------------------------------------------------------------------------
add_library(scirp_gurobi STATIC
    src/solvers/set_partitioning.cpp
)
target_include_directories(scirp_gurobi
    SYSTEM PUBLIC ${GUROBI_INCLUDE_DIR}
    PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/include
)
target_link_libraries(scirp_gurobi
    PUBLIC
        scirp_core
        ${GUROBI_CXX_LIBRARY}
        ${GUROBI_C_LIBRARY}
)
if(UNIX AND NOT APPLE)
    target_link_libraries(scirp_gurobi PUBLIC pthread dl)
endif()
scirp_set_warnings(scirp_gurobi)

# ------------------------------------------------------------------------------
# Main CLI executable
# ------------------------------------------------------------------------------
add_executable(scirp src/main.cpp)
target_link_libraries(scirp PRIVATE scirp_gurobi)
scirp_set_warnings(scirp)

# ------------------------------------------------------------------------------
# Smoke tests
# ------------------------------------------------------------------------------
if(SCIRP_BUILD_TESTS)
    enable_testing()
    add_executable(scirp_smoke_tests tests/smoke_tests.cpp)
    target_link_libraries(scirp_smoke_tests PRIVATE scirp_core)
    scirp_set_warnings(scirp_smoke_tests)
    add_test(NAME smoke_tests COMMAND scirp_smoke_tests)
endif()
