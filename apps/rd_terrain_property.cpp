#include <richdem/common/array2d.hpp>
#include <richdem/common/version.hpp>
#include <richdem/interface.hpp>
#include <richdem/io/raster.hpp>

#include <cmath>
#include <cstdlib>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>

#include "views.hpp"
using namespace richdem;

template <class T>
int perform_algorithm(std::string output, int algorithm, float z_scale, std::string analysis, Raster<T> raster) {
  const auto& dem = raster.grid;
  const auto cell = raster.meta.cell_size();
  const auto nd   = no_data(dem);

  if (!(z_scale > 0)) {
    throw std::invalid_argument("The z-scale must be positive!");
  }
  if (algorithm >= 6 && std::abs(cell.x - cell.y) > 1e-5 * cell.x) {
    throw std::invalid_argument("Curvatures can only be calculated for square cells!");
  }

  Array2D<float> result(dem.width(), dem.height());
  result.set_no_data(std::numeric_limits<float>::quiet_NaN());

  // Slopes and curvatures are proportional to the elevations. Aspects don't change.
  const auto convert = [&](const auto& func) {
    for (unsigned int i = 0; i < result.size(); i++) {
      result(i) = func(result(i) * z_scale);
    }
  };

  switch (algorithm) {
    case 1:
      slope<T>(view(dem), view(result), cell, nd);
      convert([](const double x) { return x; });
      break;
    case 2:
      slope<T>(view(dem), view(result), cell, nd);
      convert([](const double x) { return 100 * x; });
      break;
    case 3:
      slope<T>(view(dem), view(result), cell, nd);
      convert([](const double x) { return std::atan(x) * 180 / M_PI; });
      break;
    case 4:
      slope<T>(view(dem), view(result), cell, nd);
      convert([](const double x) { return std::atan(x); });
      break;
    case 5: aspect<T>(view(dem), view(result), cell, nd); break;
    case 6:
      curvature<T>(view(dem), view(result), cell.x, nd);
      convert([](const double x) { return x; });
      break;
    case 7:
      planform_curvature<T>(view(dem), view(result), cell.x, nd);
      convert([](const double x) { return x; });
      break;
    case 8:
      profile_curvature<T>(view(dem), view(result), cell.x, nd);
      convert([](const double x) { return x; });
      break;
    default: throw std::invalid_argument("Unrecognised algorithm!");
  }

  write_raster(output, result, raster.meta, analysis);

  return 0;
}

#include "router.hpp"

int main(int argc, char** argv) {
  std::string analysis = print_richdem_header(argc, argv);

  int algorithm = 0;
  float z_scale = 1;

  if (argc != 5) {
    std::cerr << "Calculate terrain attributes. Ensure that vertical and horizontal axes have the same units!"
              << std::endl;
    std::cerr << argv[0] << " <DEM file> <Output File> <Algorithm #> <Z scaling factor>" << std::endl;
    std::cerr << "Algorithms:" << std::endl;
    std::cerr << " 1: Slope (Rise/Run)   - Horn (1981)" << std::endl;
    std::cerr << " 2: Slope (Percentage) - Horn (1981)" << std::endl;
    std::cerr << " 3: Slope (Degrees)    - Horn (1981)" << std::endl;
    std::cerr << " 4: Slope (Radians)    - Horn (1981)" << std::endl;
    std::cerr << " 5: Aspect             - Horn (1981)" << std::endl;
    std::cerr << " 6: Curvature          - Zevenbergen and Thorne (1987)" << std::endl;
    std::cerr << " 7: Planform Curvature - Zevenbergen and Thorne (1987)" << std::endl;
    std::cerr << " 8: Profile Curvature  - Zevenbergen and Thorne (1987)" << std::endl;
    return -1;
  }

  algorithm = std::stoi(argv[3]);
  z_scale   = std::stof(argv[4]);

  return perform_algorithm(std::string(argv[1]), std::string(argv[2]), algorithm, z_scale, analysis);
}
