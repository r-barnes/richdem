add_executable(richdem_unittests
  fsm_tests.cpp
  interface_tests.cpp
  partitioning_tests.cpp
  test_main.cpp
  tests.cpp
  tiled_breach_tests.cpp
  tiled_flat_tests.cpp
  tiled_tests.cpp
)

target_link_libraries(richdem_unittests PRIVATE richdem)
# Progress bars make the randomized tests dramatically slower
target_compile_definitions(richdem_unittests PRIVATE RICHDEM_NO_PROGRESS)

# Not a test, but it's built along with them so that it keeps working
add_executable(benchmark_tiled_accumulation benchmark_tiled_accumulation.cpp)
target_link_libraries(benchmark_tiled_accumulation PRIVATE richdem)
target_compile_definitions(benchmark_tiled_accumulation PRIVATE RICHDEM_NO_PROGRESS)

# The tests load their data files using paths relative to this directory
add_test(
  NAME richdem_unittests
  COMMAND richdem_unittests
  WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}
)
