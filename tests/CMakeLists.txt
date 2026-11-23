add_executable(
  lers_tests
  test_predicates.cpp
  test_polygon.cpp
  test_containment.cpp
  test_geojson.cpp
  test_axis_parallel.cpp
  test_free_aspect.cpp
  test_laminar_pairs.cpp
  test_rotated.cpp)
target_link_libraries(lers_tests PRIVATE lers::lers lers_compile_options
                                          Catch2::Catch2WithMain)
# Tests may exercise internal headers.
target_include_directories(lers_tests PRIVATE ${PROJECT_SOURCE_DIR}/src)
target_compile_definitions(
  lers_tests PRIVATE LERS_TEST_DATA_DIR="${CMAKE_CURRENT_SOURCE_DIR}/data")

include(Catch)
catch_discover_tests(lers_tests)
