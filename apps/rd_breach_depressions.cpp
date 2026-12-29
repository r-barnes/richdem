#include <richdem/common/array2d.hpp>
#include <richdem/common/version.hpp>
#include <richdem/interface.hpp>
#include <richdem/io/raster.hpp>
#include <richdem/ui/cli_options.hpp>

#include <iostream>
#include <limits>
#include <optional>
#include <string>

#include "topology.hpp"
#include "views.hpp"

using namespace richdem;

struct Limits {
  uint32_t length = std::numeric_limits<uint32_t>::max();
  double depth    = std::numeric_limits<double>::infinity();
};

template <class T>
int perform_algorithm(
    std::string outputname,
    std::optional<Limits> limits,
    Topology topology,
    std::string analysis,
    Raster<T> raster) {
  auto& dem = raster.grid;

  if (limits) {
    breach_depressions_selective<T>(view(dem), view(dem), limits->length, limits->depth, no_data(dem), topology);
  } else {
    breach_depressions<T>(view(dem), view(dem), no_data(dem), topology);
  }

  write_raster(outputname, dem, raster.meta, analysis);

  return 0;
}

#include "router.hpp"

int main(int argc, char** argv) {
  CLI::App app("Eliminate depressions by breaching them");

  std::string input;
  std::string output;
  app.add_option("input", input, "Elevation model")->required();
  app.add_option("output", output, "Elevation model with fewer depressions")->required();

  Limits limits;
  const auto max_length = app.add_option("-l,--max-length", limits.length, "Greatest number of cells in a channel");
  const auto max_depth =
      app.add_option("-d,--max-depth", limits.depth, "Greatest amount by which a cell can be lowered")
          ->check(CLI::NonNegativeNumber);
  Topology topology = Topology::D8;
  add_topology(app, topology);
  app.footer(
      "If limits are given, depressions which would exceed them aren't breached.\n"
      "Use rd_fill_depressions.exe on the output to fill them.");

  CLI11_PARSE(app, argc, argv);

  const std::string analysis = print_richdem_header(argc, argv);

  const bool limited = *max_length || *max_depth;
  return perform_algorithm(input, output, limited ? std::make_optional(limits) : std::nullopt, topology, analysis);
}
