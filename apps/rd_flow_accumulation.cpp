#include <richdem/common/array2d.hpp>
#include <richdem/common/random.hpp>
#include <richdem/common/version.hpp>
#include <richdem/interface.hpp>
#include <richdem/io/raster.hpp>
#include <richdem/ui/cli_options.hpp>

#include <cstdlib>
#include <iostream>
#include <optional>
#include <stdexcept>
#include <string>
#include <vector>

#include "views.hpp"
using namespace richdem;

const std::vector<std::string> METHODS = {"D8", "D4", "Rho8", "Rho4", "Dinf", "Quinn", "Holmgren", "Freeman"};

template <class T>
int perform_algorithm(
    std::string output,
    std::string method,
    double exponent,
    uint64_t seed,
    std::string analysis,
    Raster<T> raster) {
  const auto& dem = raster.grid;
  const auto nd   = no_data(dem);

  std::vector<float> props(9 * static_cast<size_t>(dem.size()));

  if (method == "D8") {
    flow_proportions_d8<T>(view(dem), props.data(), nd);
  } else if (method == "D4") {
    flow_proportions_d4<T>(view(dem), props.data(), nd);
  } else if (method == "Rho8") {
    flow_proportions_rho8<T>(view(dem), props.data(), nd, seed);
  } else if (method == "Rho4") {
    flow_proportions_rho4<T>(view(dem), props.data(), nd, seed);
  } else if (method == "Dinf") {
    flow_proportions_dinf<T>(view(dem), props.data(), nd);
  } else if (method == "Quinn") {
    flow_proportions_quinn<T>(view(dem), props.data(), nd);
  } else if (method == "Holmgren") {
    flow_proportions_holmgren<T>(view(dem), props.data(), exponent, nd);
  } else if (method == "Freeman") {
    flow_proportions_freeman<T>(view(dem), props.data(), exponent, nd);
  } else {
    throw std::invalid_argument("Unrecognised method!");
  }

  Array2D<double> accum(dem.width(), dem.height());
  accum.set_no_data(ACCUM_NO_DATA);
  flow_accumulation(props.data(), view(accum));

  accum.scale(raster.meta.cell_size().area());

  write_raster(output, accum, raster.meta, analysis);

  return 0;
}

#include "router.hpp"

int main(int argc, char** argv) {
  CLI::App app("Calculate the area which is upstream of each cell");

  std::string input;
  std::string output;
  app.add_option("input", input, "Elevation model")->required();
  app.add_option("output", output, "Area upstream of each cell")->required();

  std::string method;
  app.add_option("-m,--method", method, "How to apportion flow")->required()->check(CLI::IsMember(METHODS));
  std::optional<double> exponent;
  app.add_option("-e,--exponent", exponent, "Required by Holmgren (suggested: 4-6) and Freeman (suggested: 1.1)");
  std::optional<uint64_t> seed;
  app.add_option("-s,--seed", seed, "Used by Rho8 and Rho4. Random if it isn't given");

  app.callback([&]() {
    const bool uses_exponent = method == "Holmgren" || method == "Freeman";
    const bool uses_seed     = method == "Rho8" || method == "Rho4";
    if (uses_exponent && !exponent) {
      throw CLI::ValidationError("--exponent", method + " requires this");
    }
    if (exponent && !uses_exponent) {
      throw CLI::ValidationError("--exponent", method + " doesn't use this");
    }
    if (seed && !uses_seed) {
      throw CLI::ValidationError("--seed", method + " doesn't use this");
    }
  });

  CLI11_PARSE(app, argc, argv);

  const std::string analysis = print_richdem_header(argc, argv);

  return perform_algorithm(
      input, output, method, exponent.value_or(0), seed ? *seed : uniform_bits<uint64_t>(), analysis);
}
