#include <richdem/common/array2d.hpp>
#include <richdem/common/version.hpp>
#include <richdem/interface.hpp>
#include <richdem/io/raster.hpp>
#include <richdem/ui/cli_options.hpp>

#include <iostream>
#include <string>

#include "views.hpp"
using namespace richdem;

template <class T>
int perform_algorithm(std::string output, std::string analysis, Raster<T> raster) {
  const auto& dem = raster.grid;

  Array2D<int32_t> labels(dem.width(), dem.height());
  labels.set_no_data(WATERSHED_NO_DATA);
  const auto count = watersheds<T>(view(dem), view(labels), no_data(dem));
  std::cout << "m Watersheds = " << count << std::endl;

  write_raster(output, labels, raster.meta, analysis);

  return 0;
}

#include "router.hpp"

int main(int argc, char** argv) {
  CLI::App app(
      "Label the cells which drain to the same place on the edge of the DEM or next to NoData. Water leaves "
      "depressions along the lowest path, so don't fill or breach them.");

  std::string input;
  std::string output;
  app.add_option("input", input, "Elevation model")->required();
  app.add_option("output", output, "Labels, which count up from 1")->required();

  CLI11_PARSE(app, argc, argv);

  const std::string analysis = print_richdem_header(argc, argv);

  return perform_algorithm(input, output, analysis);
}
