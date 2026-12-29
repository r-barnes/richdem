#include <richdem/common/array2d.hpp>
#include <richdem/common/version.hpp>
#include <richdem/interface.hpp>
#include <richdem/io/raster.hpp>

#include <cstdlib>
#include <iostream>
#include <string>

#include "views.hpp"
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

  fill_depressions<T>(view(elevations), view(elevations), no_data(elevations));

  elevations.print_stamp(5);

  Array2D<uint8_t> flowdirs(elevations.width(), elevations.height());
  flowdirs.set_no_data(FLOWDIR_NO_DATA);
  flow_directions_d8<T>(view(elevations), view(flowdirs), no_data(elevations));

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

  return perform_algorithm(argv[1], argv[2], analysis);
}
