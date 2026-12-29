cmake_minimum_required (VERSION 3.9)

project (richdem_flats
  VERSION 2.2.9
  DESCRIPTION "RichDEM Parallel Flat Resolution"
  LANGUAGES CXX
)

find_package(MPI REQUIRED)
find_package(Boost COMPONENTS iostreams)

add_executable(parallel_flat_resolution.exe main.cpp)
target_include_directories(parallel_flat_resolution.exe PRIVATE ..)
target_link_libraries(parallel_flat_resolution.exe PRIVATE MPI::MPI_CXX richdem)

if(TARGET Boost::iostreams)
  add_executable(parallel_flat_resolution_with_compression.exe main.cpp)
  target_include_directories(parallel_flat_resolution_with_compression.exe PRIVATE ..)
  target_link_libraries(parallel_flat_resolution_with_compression.exe PRIVATE MPI::MPI_CXX richdem Boost::iostreams)
  target_compile_definitions(parallel_flat_resolution_with_compression.exe PRIVATE WITH_COMPRESSION)
endif()
