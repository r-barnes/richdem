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
int perform_algorithm(std::string output, std::string analysis, Raster<T> raster) {
  const auto& dem = raster.grid;

  // Depressions consist of those cells which are raised by filling
  Array2D<T> filled(dem);
  fill_depressions<T>(view(dem), view(filled), no_data(dem));

  Array2D<uint8_t> mask(dem.width(), dem.height());
  mask.set_no_data(3);
  for (unsigned int i = 0; i < dem.size(); i++) {
    mask(i) = dem.is_no_data(i) ? mask.no_data() : (filled(i) > dem(i));
  }

  write_raster(output, mask, raster.meta, analysis);

  return 0;
}

#include "router.hpp"

int main(int argc, char** argv) {
  CLI::App app("Find the cells which are in depressions");

  std::string input;
  std::string output;
  app.add_option("input", input, "Elevation model")->required();
  app.add_option(
         "output",
         output,
         "Raster in which 1 indicates depressions, 0 indicates non-depressions, and 3 indicates NoData")
      ->required();
  CLI11_PARSE(app, argc, argv);

  const std::string analysis = print_richdem_header(argc, argv);

  return perform_algorithm(input, output, analysis);
}
