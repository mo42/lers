cmake_minimum_required(VERSION 3.20)

project(
  lers
  VERSION 0.2.0
  DESCRIPTION "Largest empty rectangles in polygons with holes"
  HOMEPAGE_URL "https://github.com/mo42/lers"
  LANGUAGES CXX)

if(CMAKE_PROJECT_NAME STREQUAL PROJECT_NAME)
  set(LERS_IS_TOP_LEVEL ON)
else()
  set(LERS_IS_TOP_LEVEL OFF)
endif()

option(LERS_BUILD_TESTS "Build the unit tests" ${LERS_IS_TOP_LEVEL})
option(LERS_BUILD_CLI "Build the lers command line tool" ${LERS_IS_TOP_LEVEL})
option(LERS_BUILD_EXAMPLES "Build the examples" ${LERS_IS_TOP_LEVEL})
option(LERS_BUILD_BENCH "Build the benchmarks (CGAL baseline if available)" OFF)
option(LERS_WARNINGS_AS_ERRORS "Treat compiler warnings as errors" OFF)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()

list(APPEND CMAKE_MODULE_PATH ${PROJECT_SOURCE_DIR}/cmake)
include(CompilerWarnings)
include(Dependencies)

add_subdirectory(src)

if(LERS_BUILD_CLI)
  add_subdirectory(apps)
endif()

if(LERS_BUILD_EXAMPLES)
  add_subdirectory(examples)
endif()

if(LERS_BUILD_BENCH)
  add_subdirectory(bench)
endif()

if(LERS_BUILD_TESTS)
  enable_testing()
  add_subdirectory(tests)
endif()
