add_executable(bench_ap bench_ap.cpp polylabel_linf.cpp)
target_link_libraries(bench_ap PRIVATE lers::lers lers_compile_options)
# Internal headers (axis_parallel/divide_conquer.hpp) for the D&C variants.
target_include_directories(bench_ap PRIVATE ${PROJECT_SOURCE_DIR}/src)

# Optional baseline: the L-infinity segment Voronoi diagram of CGAL.
find_package(CGAL QUIET)
if(CGAL_FOUND)
  message(STATUS "CGAL ${CGAL_VERSION} found: building the L-infinity baseline")
  target_sources(bench_ap PRIVATE linf_cgal.cpp)
  target_link_libraries(bench_ap PRIVATE CGAL::CGAL)
  target_compile_definitions(bench_ap PRIVATE LERS_HAVE_CGAL)
else()
  message(STATUS "CGAL not found: bench_ap without the L-infinity baseline")
endif()

add_executable(bench_rr bench_rr.cpp)
target_link_libraries(bench_rr PRIVATE lers::lers lers_compile_options)
target_include_directories(bench_rr PRIVATE ${PROJECT_SOURCE_DIR}/src)
if(CGAL_FOUND)
  target_sources(bench_rr PRIVATE linf_cgal.cpp)
  target_link_libraries(bench_rr PRIVATE CGAL::CGAL)
  target_compile_definitions(bench_rr PRIVATE LERS_HAVE_CGAL)
endif()

add_executable(bench_free bench_free.cpp)
target_link_libraries(bench_free PRIVATE lers::lers lers_compile_options)
