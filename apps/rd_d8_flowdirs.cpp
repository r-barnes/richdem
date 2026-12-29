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
int perform_algorithm(std::string output_prefix, std::string analysis, Raster<T> raster) {
  auto& dem = raster.grid;

  fill_depressions<T>(view(dem), view(dem), no_data(dem));

  Array2D<uint8_t> flowdirs(dem.width(), dem.height());
  flowdirs.set_no_data(FLOWDIR_NO_DATA);
  flow_directions_d8<T>(view(dem), view(flowdirs), no_data(dem));

  write_raster(output_prefix + "-flowdirs.tif", flowdirs, raster.meta, analysis);

  return 0;
}

#include "router.hpp"

int main(int argc, char** argv) {
  CLI::App app("Fill depressions and then determine D8 flow directions, including those of flats");

  std::string input;
  std::string output;
  app.add_option("input", input, "Elevation model")->required();
  app.add_option("output", output, "Prefix of the output file, to which -flowdirs.tif is added")->required();
  CLI11_PARSE(app, argc, argv);

  const std::string analysis = print_richdem_header(argc, argv);

  return perform_algorithm(input, output, analysis);
}
