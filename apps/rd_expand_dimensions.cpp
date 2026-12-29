#include <richdem/common/array2d.hpp>
#include <richdem/common/version.hpp>
#include <richdem/io/raster.hpp>

#include <cstdlib>
#include <iostream>
#include <stdexcept>
#include <string>
using namespace richdem;

template <class T>
int perform_algorithm(std::string outname, int new_width, int new_height, std::string analysis, Raster<T> raster) {
  if (new_width < raster.grid.width()) {
    std::cerr << "Desired width is smaller than DEM's current width!" << std::endl;
    return -1;
  }

  if (new_height < raster.grid.height()) {
    std::cerr << "Desired height is smaller than DEM's current height!" << std::endl;
    return -1;
  }

  if (!raster.grid.has_no_data()) {
    throw std::runtime_error("The raster needs a NoData value with which to fill the new cells!");
  }

  raster.grid.expand(new_width, new_height, raster.grid.no_data());

  write_raster(outname, raster.grid, raster.meta, analysis);
  return 0;
}

#include "router.hpp"

int main(int argc, char** argv) {
  std::string analysis = print_richdem_header(argc, argv);

  if (argc != 5) {
    std::cerr << argv[0] << " <Input> <Output name> <Width> <Height>" << std::endl;
    return -1;
  }

  int new_width  = std::stoi(argv[3]);
  int new_height = std::stoi(argv[4]);

  perform_algorithm(argv[1], argv[2], new_width, new_height, analysis);

  return 0;
}
