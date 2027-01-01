cmake_minimum_required(VERSION 3.16)
project(MPCC)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
    set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()

# Add local cmake directory for modules
list(APPEND CMAKE_MODULE_PATH "${CMAKE_CURRENT_SOURCE_DIR}/cmake")

# Load dependencies
include(cmake/Dependencies.cmake)

# Find Boost
find_package(Boost REQUIRED)

# Option to build only dependencies (for Docker caching)
option(BUILD_ONLY_DEPS "Build only dependencies" OFF)
option(BUILD_TESTING "Build unit tests" ON)

if(NOT BUILD_ONLY_DEPS)
    add_library(mpcc_core STATIC
            Config/types.cpp
            Config/types.h
            Config/config.h
            Config/params.cpp
            Config/track.cpp
            Config/track.h
            Spline/boost_splines.cpp
            Interfaces/hpipm_interface.cpp
            Interfaces/solver_interface.cpp
            Constraints/constraints.cpp
            Constraints/bounds.cpp
            Cost/cost.cpp
            Model/model.cpp
            Model/sim_components.cpp
            Model/sim_model.cpp
            Model/integrator.cpp
            MPC/mpc.cpp
            Plotting/plotting.cpp
            Plotting/plotting.h)

    target_include_directories(mpcc_core PUBLIC
        ${CMAKE_CURRENT_SOURCE_DIR}
        ${CMAKE_CURRENT_SOURCE_DIR}/External
        ${HTTPLIB_INCLUDE_DIR}
    )

    target_compile_options(mpcc_core PRIVATE -Wall -Wextra)

    target_link_libraries(mpcc_core PUBLIC
        hpipm
        blasfeo
        Eigen3::Eigen
        nlohmann_json::nlohmann_json
        CppAD::cppad
        CppAD::cppad_cg
        Boost::boost
        m
        pthread
        dl
    )

    # Main MPCC executable
    add_executable(MPCC main.cpp)
    target_compile_options(MPCC PRIVATE -Wall -Wextra)
    target_link_libraries(MPCC PRIVATE mpcc_core)

    # Copy visualization assets to the build directory on every build
    add_custom_target(copy_visualization ALL
        COMMAND ${CMAKE_COMMAND} -E copy_directory
        ${CMAKE_CURRENT_SOURCE_DIR}/visualization
        ${CMAKE_CURRENT_BINARY_DIR}/visualization
        COMMENT "Copying visualization assets to build directory"
    )
    add_dependencies(MPCC copy_visualization)

    # Add ADCodeGen as a subproject
    add_subdirectory(ADCodeGen)

    # Unit tests (GoogleTest)
    # Note: enable_testing() is omitted because External/CppAD defines a custom
    # target named "test", which conflicts with CTest's reserved "test" target.
    if(BUILD_TESTING)
        find_package(GTest QUIET)
        if(GTest_FOUND)
            add_executable(mpcc_tests Tests/mpcc_test.cpp)
            target_compile_options(mpcc_tests PRIVATE -Wall -Wextra)
            target_link_libraries(mpcc_tests PRIVATE mpcc_core GTest::gtest_main)
        else()
            message(STATUS "GTest not found; skipping unit tests.")
        endif()
    endif()
endif()
