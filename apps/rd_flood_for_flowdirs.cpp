#include <richdem/common/array2d.hpp>
#include <richdem/common/version.hpp>
#include <richdem/interface.hpp>
#include <richdem/io/raster.hpp>
#include <richdem/ui/cli_options.hpp>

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
  CLI::App app("Fill depressions and then determine D8 flow directions, orienting the raster so that north is up");

  std::string input;
  std::string output;
  app.add_option("input", input, "Elevation model")->required();
  app.add_option("output", output, "Flow directions")->required();
  CLI11_PARSE(app, argc, argv);

  const std::string analysis = print_richdem_header(argc, argv);

  return perform_algorithm(input, output, analysis);
}
