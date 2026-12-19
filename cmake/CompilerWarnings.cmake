# Interface target carrying the project's warning and floating-point flags.
add_library(lers_compile_options INTERFACE)

if(CMAKE_CXX_COMPILER_ID MATCHES "Clang|GNU")
  target_compile_options(
    lers_compile_options
    INTERFACE -Wall
              -Wextra
              -Wpedantic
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
  # Catch2's TEST_CASE uses __COUNTER__, flagged by -Wpedantic on clang >= 21.
  # Older clang does not know the option (an error with -Werror), so test the
  # positive form (unknown -Wno-* options are accepted silently). It must come
  # after -Wpedantic.
  include(CheckCXXCompilerFlag)
  check_cxx_compiler_flag(-Wc2y-extensions LERS_HAS_WC2Y_EXTENSIONS)
  if(LERS_HAS_WC2Y_EXTENSIONS)
    target_compile_options(lers_compile_options INTERFACE -Wno-c2y-extensions)
  endif()
  if(LERS_WARNINGS_AS_ERRORS)
    target_compile_options(lers_compile_options INTERFACE -Werror)
  endif()
elseif(MSVC)
  target_compile_options(lers_compile_options INTERFACE /W4 /fp:precise)
  if(LERS_WARNINGS_AS_ERRORS)
    target_compile_options(lers_compile_options INTERFACE /WX)
  endif()
endif()
