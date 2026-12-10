cmake_minimum_required(VERSION 3.21...4.3)

project(MOM
    VERSION 0.1.0
    DESCRIPTION "Method of moments for particle populations in reacting flows"
    LANGUAGES CXX)

if(PROJECT_SOURCE_DIR STREQUAL PROJECT_BINARY_DIR)
    message(FATAL_ERROR
        "In-source builds are not allowed. Use a separate build directory:\n"
        "  cmake -S . -B build")
endif()

list(APPEND CMAKE_MODULE_PATH "${PROJECT_SOURCE_DIR}/cmake")
include(GNUInstallDirs)

# Default build type (single-configuration generators, top-level build only)
get_property(_MOM_MULTI_CONFIG GLOBAL PROPERTY GENERATOR_IS_MULTI_CONFIG)
if(PROJECT_IS_TOP_LEVEL AND NOT _MOM_MULTI_CONFIG AND NOT CMAKE_BUILD_TYPE)
    set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
    set_property(CACHE CMAKE_BUILD_TYPE PROPERTY STRINGS
        Debug Release RelWithDebInfo MinSizeRel)
endif()

if(PROJECT_IS_TOP_LEVEL)
    set(CMAKE_EXPORT_COMPILE_COMMANDS ON)
endif()

# ============================================================================
# Options
# ============================================================================
option(MOM_BUILD_SHARED        "Build libMOM as a shared library"               OFF)
option(MOM_USE_DICTIONARY      "Enable dictionary setup (needs dictionary-parser, C++23)" OFF)
option(MOM_BUILD_TESTS         "Build the tests"                       ${PROJECT_IS_TOP_LEVEL})
option(MOM_INSTALL             "Generate install rules"                ${PROJECT_IS_TOP_LEVEL})
option(MOM_WARNINGS_AS_ERRORS  "Treat compiler warnings as errors"              OFF)
option(MOM_FETCH_EIGEN         "Download Eigen 3.4.0 when it is not found"      OFF)

set(EIGEN3_INCLUDE_DIR "" CACHE PATH
    "Eigen include directory (the one containing Eigen/Core); empty: find_package(Eigen3)")
set(DICTIONARY_DIR "" CACHE PATH
    "Root of the dictionary-parser tree (include/ and build/); used when MOM_USE_DICTIONARY=ON")

# Backward compatibility: EIGEN3_DIR was the include directory of Eigen, a
# name easily confused with Eigen3_DIR, the directory of Eigen3Config.cmake.
if(DEFINED EIGEN3_DIR)
    if(NOT EIGEN3_INCLUDE_DIR)
        set_property(CACHE EIGEN3_INCLUDE_DIR PROPERTY VALUE "${EIGEN3_DIR}")
    endif()
    message(DEPRECATION "EIGEN3_DIR is deprecated, use EIGEN3_INCLUDE_DIR "
        "(now ${EIGEN3_INCLUDE_DIR})")
    unset(EIGEN3_DIR CACHE)
    unset(EIGEN3_DIR)
endif()

# ============================================================================
# Dependencies
# ============================================================================

# Eigen (header-only, public). Precedence: a target already defined by a
# parent project, then EIGEN3_INCLUDE_DIR, then find_package, then download.
set(_MOM_EIGEN_ORIGIN "")
if(TARGET Eigen3::Eigen)
    set(_MOM_EIGEN_ORIGIN "parent project target")
elseif(EIGEN3_INCLUDE_DIR)
    if(NOT EXISTS "${EIGEN3_INCLUDE_DIR}/Eigen/Core")
        message(FATAL_ERROR
            "EIGEN3_INCLUDE_DIR=${EIGEN3_INCLUDE_DIR} does not contain Eigen/Core.")
    endif()
    set(_MOM_EIGEN_ORIGIN "${EIGEN3_INCLUDE_DIR}")
else()
    find_package(Eigen3 3.4...<6 CONFIG QUIET)
    if(Eigen3_FOUND)
        set(_MOM_EIGEN_ORIGIN "find_package (${Eigen3_VERSION}, ${Eigen3_DIR})")
    elseif(MOM_FETCH_EIGEN)
        include(FetchContent)
        # Download only: Eigen's own CMake project (tests, install rules) is
        # not configured, MOM needs its headers alone.
        FetchContent_Declare(mom_eigen
            GIT_REPOSITORY https://gitlab.com/libeigen/eigen.git
            GIT_TAG        3.4.0
            GIT_SHALLOW    TRUE
            SOURCE_SUBDIR  do-not-configure)
        FetchContent_MakeAvailable(mom_eigen)
        set_property(CACHE EIGEN3_INCLUDE_DIR PROPERTY VALUE "${mom_eigen_SOURCE_DIR}")
        set(_MOM_EIGEN_ORIGIN "downloaded 3.4.0 (${EIGEN3_INCLUDE_DIR})")
    else()
        message(FATAL_ERROR
            "Eigen (>= 3.4) not found. Either:\n"
            "  -DEIGEN3_INCLUDE_DIR=/path/to/eigen3    (directory containing Eigen/Core)\n"
            "  -DEigen3_DIR=/path/to/share/eigen3/cmake  or CMAKE_PREFIX_PATH\n"
            "  -DMOM_FETCH_EIGEN=ON                    (download Eigen 3.4.0)")
    endif()
endif()

if(NOT TARGET Eigen3::Eigen)
    add_library(Eigen3::Eigen INTERFACE IMPORTED)
    set_target_properties(Eigen3::Eigen PROPERTIES
        INTERFACE_INCLUDE_DIRECTORIES "${EIGEN3_INCLUDE_DIR}")
endif()

# dictionary-parser (optional, public)
if(MOM_USE_DICTIONARY)
    find_package(DictionaryParser MODULE)
    if(NOT DictionaryParser_FOUND)
        message(FATAL_ERROR
            "MOM_USE_DICTIONARY=ON but dictionary-parser was not found.\n"
            "Set DICTIONARY_DIR to its tree, e.g. -DDICTIONARY_DIR=/path/to/dictionary-parser\n"
            "(headers in include/, library built in build/).")
    endif()
endif()

# ============================================================================
# Targets
# ============================================================================

# Warnings, for the sources of this project only (never exported).
add_library(mom_warnings INTERFACE)
if(MSVC)
    target_compile_options(mom_warnings INTERFACE /W4 /permissive-
        $<$<BOOL:${MOM_WARNINGS_AS_ERRORS}>:/WX>)
else()
    target_compile_options(mom_warnings INTERFACE -Wall -Wextra -Wpedantic
        $<$<BOOL:${MOM_WARNINGS_AS_ERRORS}>:-Werror>)
endif()

# Usage requirements shared by MOM and MOM_headers: the two targets must be
# interchangeable, apart from the precompiled instantiations of MOM.
function(mom_add_usage_requirements target scope)
    target_include_directories(${target} ${scope}
        $<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}/include>
        $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>)
    target_link_libraries(${target} ${scope} Eigen3::Eigen)
    if(MOM_USE_DICTIONARY)
        # ParseConfig<> returns std::expected: dictionary builds need C++23.
        target_link_libraries(${target} ${scope} DictionaryParser::dictionary_parser)
        target_compile_definitions(${target} ${scope} MOM_USE_DICTIONARY)
        target_compile_features(${target} ${scope} cxx_std_23)
    else()
        target_compile_features(${target} ${scope} cxx_std_20)
    endif()
endfunction()

# MOM_headers: header-only target, for instantiating the variants with a
# custom thermodynamics backend.
add_library(MOM_headers INTERFACE)
add_library(MOM::MOM_headers ALIAS MOM_headers)
mom_add_usage_requirements(MOM_headers INTERFACE)

# MOM: the variants explicitly instantiated with BasicThermoData. Consumers
# see MOM_COMPILED_LIBRARY, which turns on the extern template declarations
# of the headers so that those instantiations are not compiled again.
if(MOM_BUILD_SHARED)
    add_library(MOM SHARED)
else()
    add_library(MOM STATIC)
endif()
add_library(MOM::MOM ALIAS MOM)

target_sources(MOM PRIVATE
    src/BrookesMoss/BrookesMoss_BasicThermoData.cpp
    src/HMOM/HMOM_BasicThermoData.cpp
    src/HMOM6/HMOM6_BasicThermoData.cpp
    src/MetalOxide/MetalOxide_BasicThermoData.cpp
    src/ThreeEquations/ThreeEquations_BasicThermoData.cpp
    src/Utilities/OutputFileColumns.cpp)

mom_add_usage_requirements(MOM PUBLIC)
target_compile_definitions(MOM INTERFACE MOM_COMPILED_LIBRARY)
target_link_libraries(MOM PRIVATE $<BUILD_INTERFACE:mom_warnings>)

# PIC also for the static library, so that it can be linked into shared
# solver libraries (OpenFOAM, Cantera, ...).
set_target_properties(MOM PROPERTIES
    CXX_EXTENSIONS OFF
    POSITION_INDEPENDENT_CODE ON
    VERSION ${PROJECT_VERSION}
    SOVERSION ${PROJECT_VERSION_MAJOR}.${PROJECT_VERSION_MINOR})

# ============================================================================
# Tests
# ============================================================================
if(MOM_BUILD_TESTS)
    enable_testing()
    add_subdirectory(tests)
endif()

# ============================================================================
# Installation and CMake package
# ============================================================================
if(MOM_INSTALL)
    include(CMakePackageConfigHelpers)
    set(_MOM_CMAKE_DIR "${CMAKE_INSTALL_LIBDIR}/cmake/MOM")

    install(TARGETS MOM MOM_headers
        EXPORT MOMTargets
        ARCHIVE DESTINATION ${CMAKE_INSTALL_LIBDIR}
        LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
        RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR})

    install(DIRECTORY include/
        DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}
        FILES_MATCHING
            PATTERN "*.hpp"
            PATTERN "*.tpp"
            PATTERN "*.h")

    install(EXPORT MOMTargets
        FILE MOMTargets.cmake
        NAMESPACE MOM::
        DESTINATION ${_MOM_CMAKE_DIR})

    # Recorded in MOMConfig.cmake as fallbacks to find the dependencies.
    set(MOM_CONFIG_EIGEN3_INCLUDE_DIR "${EIGEN3_INCLUDE_DIR}")
    set(MOM_CONFIG_DICTIONARY_DIR "${DICTIONARY_DIR}")

    configure_package_config_file(
        "${PROJECT_SOURCE_DIR}/cmake/MOMConfig.cmake.in"
        "${PROJECT_BINARY_DIR}/MOMConfig.cmake"
        INSTALL_DESTINATION ${_MOM_CMAKE_DIR})

    # 0.x: minor versions may break compatibility.
    write_basic_package_version_file(
        "${PROJECT_BINARY_DIR}/MOMConfigVersion.cmake"
        COMPATIBILITY SameMinorVersion)

    install(FILES
        "${PROJECT_BINARY_DIR}/MOMConfig.cmake"
        "${PROJECT_BINARY_DIR}/MOMConfigVersion.cmake"
        DESTINATION ${_MOM_CMAKE_DIR})

    if(MOM_USE_DICTIONARY)
        install(FILES "${PROJECT_SOURCE_DIR}/cmake/FindDictionaryParser.cmake"
            DESTINATION ${_MOM_CMAKE_DIR})
    endif()
endif()

# ============================================================================
# Summary
# ============================================================================
if(MOM_BUILD_SHARED)
    set(_MOM_LIB_TYPE "shared")
else()
    set(_MOM_LIB_TYPE "static")
endif()
if(MOM_USE_DICTIONARY)
    set(_MOM_CXX_STD "C++23")
else()
    set(_MOM_CXX_STD "C++20")
endif()

message(STATUS "")
message(STATUS "MOM ${PROJECT_VERSION} configuration")
message(STATUS "  Build type        : ${CMAKE_BUILD_TYPE}")
message(STATUS "  Library           : ${_MOM_LIB_TYPE}")
message(STATUS "  C++ standard      : ${_MOM_CXX_STD}")
message(STATUS "  Eigen             : ${_MOM_EIGEN_ORIGIN}")
message(STATUS "  Dictionary        : ${MOM_USE_DICTIONARY}")
if(MOM_USE_DICTIONARY AND DictionaryParser_LIBRARY)
    message(STATUS "    dictionary-parser ${DictionaryParser_VERSION}: ${DictionaryParser_LIBRARY}")
endif()
message(STATUS "  Tests             : ${MOM_BUILD_TESTS}")
message(STATUS "  Install rules     : ${MOM_INSTALL} (prefix ${CMAKE_INSTALL_PREFIX})")
message(STATUS "")
