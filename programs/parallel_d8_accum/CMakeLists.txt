cmake_minimum_required (VERSION 3.12)

project (richdem_pfacc
  VERSION 2.2.9
  DESCRIPTION "RichDEM Parallel D8 Flow Accumulation"
  LANGUAGES CXX
)

find_package(MPI REQUIRED)
find_package(Boost COMPONENTS iostreams)

add_executable(parallel_d8_accum.exe main.cpp)
target_include_directories(parallel_d8_accum.exe PRIVATE ..)
target_link_libraries(parallel_d8_accum.exe PRIVATE MPI::MPI_CXX richdem)

if(TARGET Boost::iostreams)
  add_executable(parallel_d8_accum_with_compression.exe main.cpp)
  target_include_directories(parallel_d8_accum_with_compression.exe PRIVATE ..)
  target_link_libraries(parallel_d8_accum_with_compression.exe PRIVATE MPI::MPI_CXX richdem Boost::iostreams)
  target_compile_definitions(parallel_d8_accum_with_compression.exe PRIVATE WITH_COMPRESSION)
endif()

#TODO
#timing:
#	$(MPICXX) $(CXXFLAGS) $(OPT_FLAGS) -o parallel_d8_accum.exe main.cpp -lipm $(GDAL_LIBS)