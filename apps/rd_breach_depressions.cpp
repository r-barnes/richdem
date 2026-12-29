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
  uint32_t length  = std::numeric_limits<uint32_t>::max();
  double depth     = std::numeric_limits<double>::infinity();
  bool constrained = false;
};

template <class T>
int perform_algorithm(
    std::string outputname,
    std::optional<Limits> limits,
    Topology topology,
    double gradient,
    std::string analysis,
    Raster<T> raster) {
  auto& dem = raster.grid;

  if (limits && limits->constrained) {
    breach_depressions_constrained<T>(
        view(dem), view(dem), limits->length, limits->depth, no_data(dem), topology, gradient);
  } else if (limits) {
    breach_depressions_selective<T>(
        view(dem), view(dem), limits->length, limits->depth, no_data(dem), topology, gradient);
  } else {
    breach_depressions<T>(view(dem), view(dem), no_data(dem), topology, gradient);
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
  const auto constrained = app.add_flag(
      "-c,--constrained",
      limits.constrained,
      "Breach depressions which would exceed the limits as far as the limits permit");
  double gradient = 0;
  app.add_option(
         "-g,--gradient",
         gradient,
         "How far channels fall with each cell. Requires floating-point elevations. By default, channels are flat.")
      ->check(CLI::Range(0., std::numeric_limits<double>::max()));
  Topology topology = Topology::D8;
  add_topology(app, topology);
  app.footer(
      "If limits are given, depressions which would exceed them aren't breached unless --constrained is used.\n"
      "Use rd_fill_depressions.exe on the output to fill them.");

  app.callback([&]() {
    if (*constrained && !*max_length && !*max_depth) {
      throw CLI::ValidationError("--constrained", "This requires --max-length or --max-depth");
    }
  });

  CLI11_PARSE(app, argc, argv);

  const std::string analysis = print_richdem_header(argc, argv);

  const bool limited = *max_length || *max_depth;
  return perform_algorithm(
      input, output, limited ? std::make_optional(limits) : std::nullopt, topology, gradient, analysis);
}
