add_library(
  lers
  geometry/predicates.cpp
  geometry/segment.cpp
  geometry/polygon.cpp
  geometry/containment.cpp
  core/frame_square.cpp
  axis_parallel/axis_parallel.cpp
  axis_parallel/divide_conquer.cpp
  axis_parallel/laminar_pairs.cpp
  rotated/rotated.cpp
  rotated/exact.cpp
  io/geojson.cpp
  io/trace_json.cpp)
add_library(lers::lers ALIAS lers)

target_include_directories(
  lers
  PUBLIC $<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}/include>
  # Internal headers (core/, axis_parallel/, ...) are visible to the tests.
  PRIVATE ${CMAKE_CURRENT_SOURCE_DIR})
target_compile_features(lers PUBLIC cxx_std_20)
target_link_libraries(
  lers
  PRIVATE lers_compile_options
          $<BUILD_INTERFACE:nlohmann_json::nlohmann_json>)
