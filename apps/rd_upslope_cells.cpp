#include <richdem/common/array2d.hpp>
#include <richdem/common/version.hpp>
#include <richdem/interface.hpp>
#include <richdem/io/raster.hpp>
#include <richdem/ui/cli_options.hpp>

#include <cmath>
#include <cstdint>
#include <stdexcept>
#include <string>
#include <utility>

#include "flow_metric.hpp"
#include "views.hpp"
using namespace richdem;

constexpr uint8_t UPSLOPE_NO_DATA = 255;

template <class T>
int perform_algorithm(
    std::string targets_name,
    std::string output,
    FlowMetric metric,
    std::string analysis,
    Raster<T> raster) {
  const auto& dem         = raster.grid;
  const auto targets_file = read_raster<double>(targets_name).grid;
  if (targets_file.width() != dem.width() || targets_file.height() != dem.height()) {
    throw std::invalid_argument("The targets and the DEM have different dimensions!");
  }

  Array2D<uint8_t> targets(dem.width(), dem.height());
  for (uint64_t i = 0; i < targets.size(); i++) {
    targets(i) = targets_file(i) != 0 && !std::isnan(targets_file(i)) && !targets_file.is_no_data(i);
  }

  Array2D<uint8_t> upslope(dem.width(), dem.height());
  if (metric.method.empty()) {
    Array2D<uint8_t> flowdirs(dem.width(), dem.height());
    flow_directions_least_cost<T>(view(dem), view(flowdirs), no_data(dem));
    upslope_cells_from_d8<uint8_t>(view(flowdirs), view(std::as_const(targets)), view(upslope), FLOWDIR_NO_DATA);
  } else {
    upslope_cells(flow_proportions(metric, dem).data(), view(std::as_const(targets)), view(upslope));
  }

  upslope.set_no_data(UPSLOPE_NO_DATA);
  for (uint64_t i = 0; i < upslope.size(); i++) {
    if (dem.is_no_data(i)) {
      upslope(i) = UPSLOPE_NO_DATA;
    }
  }

  write_raster(output, upslope, raster.meta, analysis);

  return 0;
}

#include "router.hpp"

int main(int argc, char** argv) {
  CLI::App app("Find the cells from which water reaches any of a set of targets, such as a gauge, stream, or lake");

  std::string input;
  std::string targets;
  std::string output;
  app.add_option("input", input, "Elevation model")->required();
  app.add_option("targets", targets, "Raster in which cells other than 0 and NoData are targets")->required();
  app.add_option("output", output, "Raster in which 1 indicates the targets and the cells upslope of them")->required();

  FlowMetric metric;
  add_flow_metric(
      app,
      metric,
      "How to apportion flow. Water stops in depressions. By default, water goes to one neighbour and leaves "
      "depressions along the lowest path, so don't fill or breach them.");

  CLI11_PARSE(app, argc, argv);

  const std::string analysis = print_richdem_header(argc, argv);

  return perform_algorithm(input, targets, output, metric, analysis);
}
