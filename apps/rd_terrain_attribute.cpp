#include <richdem/common/array2d.hpp>
#include <richdem/common/version.hpp>
#include <richdem/interface.hpp>
#include <richdem/io/raster.hpp>
#include <richdem/ui/cli_options.hpp>

#include <cmath>
#include <cstdlib>
#include <iostream>
#include <limits>
#include <numbers>
#include <stdexcept>
#include <string>
#include <vector>

#include "views.hpp"
using namespace richdem;

const std::vector<std::string> ATTRIBUTES = {
    "slope_riserun",
    "slope_percentage",
    "slope_degrees",
    "slope_radians",
    "aspect",
    "curvature",
    "planform_curvature",
    "profile_curvature",
    "minimum_curvature",
    "maximum_curvature"};

template <class T>
int perform_algorithm(
    std::string output,
    std::string attribute,
    double z_scale,
    std::string analysis,
    Raster<T> raster) {
  const auto& dem = raster.grid;
  const auto cell = raster.meta.cell_size();
  const auto nd   = no_data(dem);

  const bool is_slope = attribute.rfind("slope", 0) == 0;

  if (!is_slope && attribute != "aspect" && std::abs(cell.x - cell.y) > 1e-5 * cell.x) {
    throw std::invalid_argument("Curvatures can only be calculated for square cells!");
  }

  Array2D<float> result(dem.width(), dem.height());
  result.set_no_data(std::numeric_limits<float>::quiet_NaN());

  if (is_slope) {
    slope<T>(view(dem), view(result), cell, nd);
  } else if (attribute == "aspect") {
    aspect<T>(view(dem), view(result), cell, nd);
  } else if (attribute == "curvature") {
    curvature<T>(view(dem), view(result), cell.x, nd);
  } else if (attribute == "planform_curvature") {
    planform_curvature<T>(view(dem), view(result), cell.x, nd);
  } else if (attribute == "profile_curvature") {
    profile_curvature<T>(view(dem), view(result), cell.x, nd);
  } else if (attribute == "minimum_curvature") {
    minimum_curvature<T>(view(dem), view(result), cell.x, nd);
  } else if (attribute == "maximum_curvature") {
    maximum_curvature<T>(view(dem), view(result), cell.x, nd);
  } else {
    throw std::invalid_argument("Unrecognised attribute!");
  }

  // Slopes and curvatures are proportional to the elevations. Aspects don't change.
  if (attribute != "aspect") {
    for (unsigned int i = 0; i < result.size(); i++) {
      const double val = result(i) * z_scale;
      if (attribute == "slope_percentage") {
        result(i) = 100 * val;
      } else if (attribute == "slope_degrees") {
        result(i) = std::atan(val) * 180 / std::numbers::pi;
      } else if (attribute == "slope_radians") {
        result(i) = std::atan(val);
      } else {
        result(i) = val;
      }
    }
  }

  write_raster(output, result, raster.meta, analysis);

  return 0;
}

#include "router.hpp"

int main(int argc, char** argv) {
  CLI::App app("Calculate a terrain attribute");

  std::string input;
  std::string output;
  app.add_option("input", input, "Elevation model")->required();
  app.add_option("output", output, "Terrain attribute")->required();

  std::string attribute;
  app.add_option("-a,--attrib", attribute, "Terrain attribute to calculate")
      ->required()
      ->check(CLI::IsMember(ATTRIBUTES));
  double z_scale = 1;
  app.add_option("-z,--zscale", z_scale, "Scale elevations by this factor. Use it to convert them to horizontal units.")
      ->check(CLI::PositiveNumber);
  app.footer("Slope and aspect follow Horn (1981). Curvatures follow Zevenbergen and Thorne (1987).");

  CLI11_PARSE(app, argc, argv);

  const std::string analysis = print_richdem_header(argc, argv);

  return perform_algorithm(input, output, attribute, z_scale, analysis);
}
