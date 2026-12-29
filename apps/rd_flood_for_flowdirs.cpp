#include <richdem/common/Array2D.hpp>
#include <richdem/common/version.hpp>
#include <richdem/depressions/Barnes2014.hpp>
#include <richdem/flats/flats.hpp>
#include <richdem/io/raster.hpp>
#include <richdem/methods/d8_methods.hpp>

#include <cstdlib>
#include <iostream>
#include <string>
using namespace richdem;

template <class T>
int perform_algorithm(std::string outputname, std::string analysis, Raster<T> raster) {
  auto& elevations = raster.grid;

  // Orientate the raster so that x increases to the east and y to the south
  const auto gt    = raster.meta.geotransform.value_or(std::array<double, 6>{0, 1, 0, 0, 0, -1});
  const bool flipH = gt[1] < 0;
  const bool flipV = gt[5] > 0;

  if (flipH) {
    elevations.flip_horz();
  }
  if (flipV) {
    elevations.flip_vert();
  }

  priority_flood_barnes2014<Topology::D8>(elevations);

  elevations.print_stamp(5);

  Array2D<uint8_t> flowdirs;

  resolve_flats_flowdirs(elevations, flowdirs);

  flowdirs.print_stamp(5);

  // Restore the original orientation
  if (flipH) {
    flowdirs.flip_horz();
  }
  if (flipV) {
    flowdirs.flip_vert();
  }

  flowdirs.print_stamp(5);

  write_raster(outputname, flowdirs, raster.meta, analysis);

  return 0;
}

#include "router.hpp"

int main(int argc, char** argv) {
  std::string analysis = print_richdem_header(argc, argv);

  if (argc != 3) {
    std::cerr << argv[0] << " <Input filename> <Output filename>" << std::endl;
    return -1;
  }

  perform_algorithm(argv[1], argv[2], analysis);

  return 0;
}
