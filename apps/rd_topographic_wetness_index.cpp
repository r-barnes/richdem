#include <richdem/common/version.hpp>
#include <richdem/interface.hpp>
#include <richdem/ui/cli_options.hpp>

#include <string>

#include "flow_index.hpp"

int main(int argc, char** argv) {
  CLI::App app("Calculate the topographic wetness index, which shows where water tends to gather");

  std::string accumulation;
  std::string slope;
  std::string output;
  app.add_option("accumulation", accumulation, "Number of cells upstream of each cell, from rd_flow_accumulation.exe")
      ->required();
  app.add_option("slope", slope, "Slopes, from rd_terrain_attribute.exe --attrib slope_riserun")->required();
  app.add_option("output", output, "ln(specific catchment area / slope)")->required();

  double min_slope = 0.001;
  app.add_option("-m,--min-slope", min_slope, "Lesser slopes are raised to this (Default: 0.001)")
      ->check(CLI::PositiveNumber);

  CLI11_PARSE(app, argc, argv);

  const std::string analysis = richdem::print_richdem_header(argc, argv);

  return write_flow_index(
      accumulation,
      slope,
      output,
      analysis,
      [&](const auto& accum, const auto& gradient, const auto& out, const auto cell) {
        richdem::topographic_wetness_index(accum, gradient, out, cell, min_slope);
      });
}
