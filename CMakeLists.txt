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

add_subdirectory(apps)

if(MPI_CXX_FOUND)
  add_subdirectory(programs/parallel_priority_flood)
  add_subdirectory(programs/parallel_d8_accum)
  add_subdirectory(programs/parallel_breach)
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

# Only src/version.cpp is compiled with the hash and the time. The time changes whenever
# CMake runs, so if these were options of the library, every file of RichDEM and of every
# project which links to it would be recompiled each time. The file has a target of its
# own because the Makefile generators recompile all of a target's files if the options of
# any one of them change.
add_library(richdem_version OBJECT src/version.cpp)
target_include_directories(richdem_version PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/include")
target_compile_features(richdem_version PRIVATE cxx_std_20)
set_target_properties(richdem_version PROPERTIES POSITION_INDEPENDENT_CODE ON)
target_compile_definitions(richdem_version
  PRIVATE
    "RICHDEM_GIT_HASH=\"${RICHDEM_GIT_HASH}\""
    "RICHDEM_COMPILE_TIME=\"${RICHDEM_TIMESTAMP}\""
)

add_library(richdem
  $<TARGET_OBJECTS:richdem_version>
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
