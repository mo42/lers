add_executable(lers_quickstart quickstart.cpp)
target_link_libraries(lers_quickstart PRIVATE lers::lers lers_compile_options)

add_executable(lers_gallery gallery.cpp)
target_link_libraries(lers_gallery PRIVATE lers::lers lers_compile_options)
