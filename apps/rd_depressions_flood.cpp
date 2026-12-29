#include <richdem/common/array2d.hpp>
#include <richdem/common/version.hpp>
#include <richdem/interface.hpp>
#include <richdem/io/raster.hpp>
#include <richdem/ui/cli_options.hpp>

#include <cstdlib>
#include <iostream>
#include <optional>
#include <string>

#include "views.hpp"

using namespace richdem;

template <class T>
int perform_algorithm(
    std::string outputname,
    std::optional<uint64_t> max_size,
    std::string analysis,
    Raster<T> raster) {
  auto& dem = raster.grid;

  if (max_size) {
    fill_small_depressions<T>(view(dem), view(dem), *max_size, no_data(dem));
  } else {
    fill_depressions<T>(view(dem), view(dem), no_data(dem));
  }

  write_raster(outputname, dem, raster.meta, analysis);

  return 0;
}

#include "router.hpp"

int main(int argc, char** argv) {
  CLI::App app("Eliminate depressions by filling them");

  std::string input;
  std::string output;
  app.add_option("input", input, "Elevation model")->required();
  app.add_option("output", output, "Elevation model without depressions")->required();

  std::optional<uint64_t> max_size;
  app.add_option("-m,--max-size", max_size, "Only fill depressions with at most this many cells");

  CLI11_PARSE(app, argc, argv);

  const std::string analysis = print_richdem_header(argc, argv);

  return perform_algorithm(input, output, max_size, analysis);
}
