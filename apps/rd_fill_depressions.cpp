#include <richdem/common/array2d.hpp>
#include <richdem/common/version.hpp>
#include <richdem/interface.hpp>
#include <richdem/io/raster.hpp>
#include <richdem/ui/cli_options.hpp>

#include <cstdlib>
#include <iostream>
#include <optional>
#include <stdexcept>
#include <string>
#include <type_traits>

#include "topology.hpp"
#include "views.hpp"

using namespace richdem;

template <class T>
int perform_algorithm(
    std::string outputname,
    std::optional<uint64_t> max_size,
    bool gradient,
    Topology topology,
    std::string analysis,
    Raster<T> raster) {
  auto& dem = raster.grid;

  if (max_size) {
    fill_small_depressions<T>(view(dem), view(dem), *max_size, no_data(dem), topology);
  } else if (!gradient) {
    fill_depressions<T>(view(dem), view(dem), no_data(dem), topology);
  } else if constexpr (std::is_floating_point_v<T>) {
    fill_depressions_epsilon<T>(view(dem), view(dem), no_data(dem), topology);
  } else {
    throw std::invalid_argument("--gradient requires floating-point elevations!");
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
  const auto max_size_option =
      app.add_option("-m,--max-size", max_size, "Only fill depressions with at most this many cells");
  bool gradient = false;
  app.add_flag("-g,--gradient", gradient, "Slope filled depressions ever so slightly so that every cell drains")
      ->excludes(max_size_option);
  Topology topology = Topology::D8;
  add_topology(app, topology);

  CLI11_PARSE(app, argc, argv);

  const std::string analysis = print_richdem_header(argc, argv);

  return perform_algorithm(input, output, max_size, gradient, topology, analysis);
}
