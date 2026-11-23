# Interface target carrying the project's warning and floating-point flags.
add_library(lers_compile_options INTERFACE)

if(CMAKE_CXX_COMPILER_ID MATCHES "Clang|GNU")
  target_compile_options(
    lers_compile_options
    INTERFACE -Wall
              -Wextra
              -Wpedantic
              # Catch2's TEST_CASE uses __COUNTER__ (flagged by clang >= 21).
              $<$<CXX_COMPILER_ID:Clang>:-Wno-c2y-extensions>
              -Wconversion
              -Wsign-conversion
              -Wshadow
              -Wold-style-cast
              -Woverloaded-virtual
              -Wnon-virtual-dtor
              -Wformat=2
              -Wmissing-declarations
              -Wundef
              # The exact predicates rely on unfused, correctly rounded
              # IEEE-754 arithmetic.
              -ffp-contract=off
              -fno-fast-math)
  if(LERS_WARNINGS_AS_ERRORS)
    target_compile_options(lers_compile_options INTERFACE -Werror)
  endif()
elseif(MSVC)
  target_compile_options(lers_compile_options INTERFACE /W4 /fp:precise)
  if(LERS_WARNINGS_AS_ERRORS)
    target_compile_options(lers_compile_options INTERFACE /WX)
  endif()
endif()
