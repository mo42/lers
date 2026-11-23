add_executable(lers_cli lers_cli.cpp)
set_target_properties(lers_cli PROPERTIES OUTPUT_NAME lers)
target_link_libraries(lers_cli PRIVATE lers::lers lers_compile_options)

add_executable(lers_validate lers_validate.cpp)
target_link_libraries(lers_validate PRIVATE lers::lers lers_compile_options)
