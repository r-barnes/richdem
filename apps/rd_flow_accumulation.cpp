#include <richdem/common/array2d.hpp>
#include <richdem/common/version.hpp>
#include <richdem/interface.hpp>
#include <richdem/io/raster.hpp>
#include <richdem/ui/cli_options.hpp>

#include <string>

#include "flow_metric.hpp"
#include "views.hpp"
using namespace richdem;

template <class T>
int perform_algorithm(std::string output, FlowMetric metric, std::string analysis, Raster<T> raster) {
  const auto& dem  = raster.grid;
  const auto props = flow_proportions(metric, dem);

  Array2D<double> accum(dem.width(), dem.height());
  accum.set_no_data(ACCUM_NO_DATA);
  flow_accumulation(props.data(), view(accum));

  write_raster(output, accum, raster.meta, analysis);

  return 0;
}

#include "router.hpp"

int main(int argc, char** argv) {
  CLI::App app("Calculate the number of cells whose flow passes through each cell");

  std::string input;
  std::string output;
  app.add_option("input", input, "Elevation model")->required();
  app.add_option("output", output, "Number of cells upstream of each cell, including itself")->required();

  FlowMetric metric;
  add_flow_metric(app, metric, "How to apportion flow")->required();

  CLI11_PARSE(app, argc, argv);

  const std::string analysis = print_richdem_header(argc, argv);

  return perform_algorithm(input, output, metric, analysis);
}
