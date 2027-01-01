#include <richdem/common/array2d.hpp>
#include <richdem/common/version.hpp>
#include <richdem/io/raster.hpp>
#include <richdem/ui/cli_options.hpp>

#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <stdexcept>
#include <string>
using namespace richdem;

template <class T>
int perform_algorithm(std::string outname, int64_t new_width, int64_t new_height, std::string analysis, Raster<T> raster) {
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
  CLI::App app("Enlarge a raster by adding NoData cells to its right and bottom");

  std::string input;
  std::string output;
  app.add_option("input", input, "Raster")->required();
  app.add_option("output", output, "Larger raster")->required();

  int64_t width  = 0;
  int64_t height = 0;
  app.add_option("width", width, "Width of the output")->required();
  app.add_option("height", height, "Height of the output")->required();

  CLI11_PARSE(app, argc, argv);

  const std::string analysis = print_richdem_header(argc, argv);

  return perform_algorithm(input, output, width, height, analysis);
}
