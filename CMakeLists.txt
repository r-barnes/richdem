cmake_minimum_required (VERSION 3.12)

# The version is defined in only one place. Drop any suffix, such as `.dev0`, since
# CMake doesn't understand it.
file(STRINGS include/richdem/common/version.hpp RICHDEM_VERSION_LINE REGEX "^#define RICHDEM_VERSION ")
string(REGEX MATCH "[0-9]+\\.[0-9]+\\.[0-9]+" RICHDEM_VERSION "${RICHDEM_VERSION_LINE}")

project(richdem
  VERSION ${RICHDEM_VERSION}
  DESCRIPTION "High-performance terrain analysis"
  LANGUAGES CXX
)

cmake_policy(SET CMP0077 NEW)

find_package(GDAL)
find_package(OpenMP REQUIRED)
find_package(MPI)
find_package(Boost COMPONENTS serialization)

set(CMAKE_MACOSX_RPATH 1)
set(BUILD_SHARED_LIBS ON)
set(CMAKE_WINDOWS_EXPORT_ALL_SYMBOLS ON)

# Applies to everything built here, but not to projects which link to RichDEM. This has to
# come before the calls to `add_subdirectory`.
if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang" AND NOT MSVC)
  add_compile_options(
    -Wall
    -Waddress
    -Wdeprecated
    -Wdeprecated-copy
    -Wdeprecated-copy-dtor
    -Wdeprecated-declarations
    -Wimplicit-fallthrough
    -Wmisleading-indentation
    -Wmismatched-tags
    -Wmissing-braces
    -Wtautological-compare
    -Wunused
    -Wunused-but-set-parameter
    -Wunused-but-set-variable
    -Wunused-function
    -Wunused-label
    -Wunused-local-typedefs
    -Wunused-parameter
    -Wunused-result
    -Wunused-value
    -Wunused-variable
  )
  # GCC either doesn't have these or includes them in -Wall
  if(CMAKE_CXX_COMPILER_ID MATCHES "Clang")
    add_compile_options(
      # Some of these don't exist in older versions
      -Wno-unknown-warning-option
      -Wambiguous-reversed-operator
      -Wbitwise-instead-of-logical
      -Wdangling
      -Wdeprecated-copy-with-user-provided-copy
      -Wdeprecated-dynamic-exception-spec
      -Wdeprecated-implementations
      -Wdeprecated-redundant-constexpr-static-def
      -Wdeprecated-this-capture
      -Wenum-compare
      -Wgcc-compat
      -Wheader-hygiene
      -Wimplicitly-unsigned-literal
      -Wimport-preprocessor-directive-pedantic
      -Wincompatible-function-pointer-types
      -Winfinite-recursion
      -Wmove
      -Wnull-conversion
      -Wpacked-non-pod
      -Wparentheses
      -Wpessimizing-move
      -Wself-assign
      -Wsemicolon-before-method-body
      -Wshift-sign-overflow
      -Wstring-concatenation
      -Wstring-conversion
      -Wtautological-constant-in-range-compare
      -Wthread-safety
      -Wundefined-var-template
      -Wuninitialized
      -Wuninitialized-const-reference
      -Wunreachable-code-break
      -Wunreachable-code-fallthrough
      -Wunused-const-variable
      -Wunused-exception-parameter
      -Wvexing-parse
    )
  else()
    # Level 1 ignores headers, as Clang does. Otherwise, each file would warn about every
    # constant it includes but doesn't use, even those from GDAL.
    add_compile_options(-Wunused-const-variable=1)
  endif()
endif()

add_subdirectory(apps)

if(MPI_CXX_FOUND)
  add_subdirectory(programs/parallel_priority_flood)
  add_subdirectory(programs/parallel_d8_accum)
  add_subdirectory(programs/parallel_breach)
  add_subdirectory(programs/parallel_flat_resolution)
else()
  message(WARNING "MPI not found; will not compile parallel programs for large-scale datasets.")
endif()
option(USE_GDAL "Whether or not to compile with GDAL." ON)
option(RICHDEM_NO_PROGRESS "Whether or not to show progress bars." OFF)
option(RICHDEM_LOGGING "Whether or not to compile with logging enabled." OFF)
option(WITH_TESTS "Build unit test executable" ON)

list(APPEND CMAKE_MODULE_PATH "${CMAKE_CURRENT_SOURCE_DIR}/cmake/")
include(GetGitRevisionDescription)
get_git_head_revision(GIT_REFSPEC RICHDEM_GIT_HASH)

STRING(TIMESTAMP RICHDEM_TIMESTAMP UTC)

add_library(richdem
  src/richdem.cpp
  src/random.cpp
  src/gdal.cpp
  src/raster.cpp
  src/interface.cpp

  src/terrain_generation/terrain_generation.cpp
  src/terrain_generation/perlin_noise.cpp
)

# set_target_properties(richdem PROPERTIES VERSION ${PROJECT_VERSION})
# set_target_properties(richdem PROPERTIES SOVERSION 2)

target_include_directories(richdem
  PUBLIC
    $<INSTALL_INTERFACE:include>
    $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
)

target_compile_features(richdem
  PUBLIC
    cxx_std_20
)

if(OpenMP_CXX_FOUND)
  target_link_libraries(richdem PUBLIC OpenMP::OpenMP_CXX)
endif()

if(Boost_SERIALIZATION_FOUND)
  target_compile_definitions(richdem PUBLIC -DRICHDEM_USE_BOOST_SERIALIZATION)
  target_link_libraries(richdem PUBLIC Boost::serialization)
endif()

target_compile_options(richdem
  PUBLIC
    -DRICHDEM_GIT_HASH="${RICHDEM_GIT_HASH}"
    -DRICHDEM_COMPILE_TIME="${RICHDEM_TIMESTAMP}"
)

if(RICHDEM_NO_PROGRESS)
  target_compile_options(richdem
    PUBLIC
      -DRICHDEM_NO_PROGRESS
  )
endif()

if(RICHDEM_LOGGING)
  target_compile_options(richdem PUBLIC -DRICHDEM_LOGGING)
endif()

if(USE_GDAL AND GDAL_FOUND)
  message(STATUS "Compiling RichDEM with GDAL.")
  target_link_libraries(richdem PUBLIC ${GDAL_LIBRARY})
  target_include_directories(richdem PUBLIC ${GDAL_INCLUDE_DIR})
  target_compile_options(richdem PUBLIC -DUSEGDAL)
else()
  message(WARNING "Compiling RichDEM without GDAL!")
endif()

if(WITH_TESTS)
  enable_testing()
  add_subdirectory(tests)
endif()

install(
  TARGETS richdem
  LIBRARY DESTINATION "lib"
  ARCHIVE DESTINATION "lib"
  RUNTIME DESTINATION "bin"
)
install(DIRECTORY include/richdem DESTINATION include)


file(GLOB_RECURSE FILES_TO_FORMAT
  "${CMAKE_SOURCE_DIR}/*.cpp"
  "${CMAKE_SOURCE_DIR}/*.cu"
  "${CMAKE_SOURCE_DIR}/*.h"
  "${CMAKE_SOURCE_DIR}/*.hpp"
)

list(FILTER FILES_TO_FORMAT EXCLUDE REGEX "${CMAKE_BINARY_DIR}/.*")
list(FILTER FILES_TO_FORMAT EXCLUDE REGEX "${CMAKE_SOURCE_DIR}/include/cereal/.*")
add_custom_target(
    format
    COMMAND clang-format -i ${FILES_TO_FORMAT}
)
