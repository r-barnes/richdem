#include <richdem/common/Array2D.hpp>
#include <richdem/common/version.hpp>
#include <richdem/io/raster.hpp>
#include <richdem/methods/terrain_attributes.hpp>

#include <cstdlib>
#include <iostream>
#include <string>
using namespace richdem;

template <class T>
int perform_algorithm(std::string output, int algorithm, float z_scale, std::string analysis, Raster<T> raster) {
  const auto& dem = raster.grid;
  const auto cell = raster.meta.cell_size();

  Array2D<float> result;

  switch (algorithm) {
    case 1:
      ta_slope_riserun(dem, result, cell, z_scale);
      break;
    case 2:
      ta_slope_percentage(dem, result, cell, z_scale);
      break;
    case 3:
      ta_slope_degrees(dem, result, cell, z_scale);
      break;
    case 4:
      ta_slope_radians(dem, result, cell, z_scale);
      break;
    case 5:
      ta_aspect(dem, result, cell, z_scale);
      break;
    case 6:
      ta_curvature(dem, result, cell, z_scale);
      break;
    case 7:
      ta_planform_curvature(dem, result, cell, z_scale);
      break;
    case 8:
      ta_profile_curvature(dem, result, cell, z_scale);
      break;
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
    std::cerr << " 5: Apsect             - Horn (1981)" << std::endl;
    std::cerr << " 6: Curvature          - Zevenbergen and Thorne (1987)" << std::endl;
    std::cerr << " 7: Planform Curvature - Zevenbergen and Thorne (1987)" << std::endl;
    std::cerr << " 8: Profile Curvature  - Zevenbergen and Thorne (1987)" << std::endl;
    return -1;
  }

  algorithm = std::stoi(argv[3]);
  z_scale   = std::stof(argv[4]);

  return perform_algorithm(std::string(argv[1]), std::string(argv[2]), algorithm, z_scale, analysis);
}
