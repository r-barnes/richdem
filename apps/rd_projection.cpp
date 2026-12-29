#include <richdem/common/array2d.hpp>
#include <richdem/common/version.hpp>
#include <richdem/io/raster.hpp>
#include <richdem/ui/cli_options.hpp>

#include <iomanip>
#include <iostream>
#include <string>
using namespace richdem;

template <class T>
int perform_algorithm(std::string outputfile, std::string templatefile, std::string analysis, Raster<T> raster) {
  if (templatefile[0] == ':') {
    raster.meta.projection = templatefile.substr(1);  // Leave off the colon
  } else {
    const auto info        = read_raster_info(templatefile);
    raster.meta.projection = info.meta.projection;
  }

  write_raster(outputfile, raster.grid, raster.meta, analysis);

  return 0;
}

#include "router.hpp"

int main(int argc, char** argv) {
  CLI::App app("Change the projection of a raster. Cells are unaffected.");

  std::string input;
  std::string output;
  app.add_option("input", input, "Raster")->required();
  app.add_option("output", output, "Raster with the new projection")->required();

  std::string projection;
  app.add_option("projection", projection, "Raster whose projection is copied or a projection preceded by a colon")
      ->required();

  CLI11_PARSE(app, argc, argv);

  const std::string analysis = print_richdem_header(argc, argv);

  return perform_algorithm(input, output, projection, analysis);
}
