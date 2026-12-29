#include <richdem/common/array2d.hpp>
#include <richdem/common/version.hpp>
#include <richdem/depressions/barnes2014.hpp>
#include <richdem/flats/flats.hpp>
#include <richdem/io/raster.hpp>
#include <richdem/methods/d8_methods.hpp>

#include <cstdlib>
#include <iostream>
#include <string>

using namespace richdem;

template <class T>
int perform_algorithm(std::string output_prefix, std::string analysis, Raster<T> raster) {
  auto& elevations = raster.grid;

  priority_flood_barnes2014<Topology::D8>(elevations);

  Array2D<uint8_t> flowdirs;

  resolve_flats_flowdirs(elevations, flowdirs);

  write_raster(output_prefix + "-flowdirs.tif", flowdirs, raster.meta, analysis);

  return 0;
}

#include "router.hpp"

int main(int argc, char** argv) {
  std::string analysis = print_richdem_header(argc, argv);

  if (argc != 3) {
    std::cerr << argv[0] << " <INPUT> <OUTPUT_PREFIX>" << std::endl;
    return -1;
  }

  perform_algorithm(argv[1], argv[2], analysis);

  return 0;
}
