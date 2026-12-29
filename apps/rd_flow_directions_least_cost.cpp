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

  Array2D<uint8_t> flowdirs(dem.width(), dem.height());
  flowdirs.set_no_data(FLOWDIR_NO_DATA);
  flow_directions_least_cost<T>(view(dem), view(flowdirs), no_data(dem));

  write_raster(output, flowdirs, raster.meta, analysis);

  return 0;
}

#include "router.hpp"

int main(int argc, char** argv) {
  CLI::App app(
      "Determine D8 flow directions. Water leaves depressions along the lowest path, so don't fill or breach them.");

  std::string input;
  std::string output;
  app.add_option("input", input, "Elevation model")->required();
  app.add_option("output", output, "Flow directions")->required();

  CLI11_PARSE(app, argc, argv);

  const std::string analysis = print_richdem_header(argc, argv);

  return perform_algorithm(input, output, analysis);
}
