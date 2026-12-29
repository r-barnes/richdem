#include <richdem/common/array2d.hpp>
#include <richdem/common/version.hpp>
#include <richdem/depressions/barnes2014.hpp>
#include <richdem/depressions/zhou2016.hpp>
#include <richdem/io/raster.hpp>

#include <cstdlib>
#include <iostream>
#include <string>

using namespace richdem;

template <class T>
int perform_algorithm(std::string outputname, uint32_t max_dep_size, std::string analysis, Raster<T> raster) {
  if (max_dep_size == 0) {
    priority_flood_zhou2016(raster.grid);
  } else {
    priority_flood_barnes2014_max_dep<Topology::D8>(raster.grid, max_dep_size);
  }

  write_raster(outputname, raster.grid, raster.meta, analysis);

  return 0;
}

#include "router.hpp"

int main(int argc, char** argv) {
  std::string analysis = print_richdem_header(argc, argv);

  if (argc != 4) {
    std::cerr << "Eliminate all depressions via flooding." << std::endl;
    std::cerr << argv[0] << " <Input> <Output name> <Maximum Depression Size>" << std::endl;
    std::cerr << "\t<Maximum Depression Size> - Depressions larger than this are not flooded." << std::endl;
    std::cerr << "                              Use `0` to flood all depressions.            " << std::endl;
    return -1;
  }

  uint32_t max_dep_size = std::stoul(argv[3]);

  return perform_algorithm(argv[1], argv[2], max_dep_size, analysis);
}
