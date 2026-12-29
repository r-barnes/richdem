add_executable(richdem_unittests
  fsm_tests.cpp
  interface_tests.cpp
  test_main.cpp
  tests.cpp
  tiled_breach_tests.cpp
  tiled_tests.cpp
)

target_link_libraries(richdem_unittests PRIVATE richdem)
target_compile_features(richdem_unittests PRIVATE cxx_std_17)
# Progress bars make the randomized tests dramatically slower
target_compile_definitions(richdem_unittests PRIVATE RICHDEM_NO_PROGRESS)

# The tests load their data files using paths relative to this directory
add_test(
  NAME richdem_unittests
  COMMAND richdem_unittests
  WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}
)
