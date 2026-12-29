#include <richdem/common/array2d.hpp>
#include <richdem/common/version.hpp>
#include <richdem/interface.hpp>
#include <richdem/io/raster.hpp>

#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <string>

#include "views.hpp"
using namespace richdem;

template <class T>
int perform_algorithm(const double zscale, std::string analysis, Raster<T> raster) {
  const auto& elevation = raster.grid;
  const auto cell       = raster.meta.cell_size();

  const double sa_without_topo = elevation.num_data_cells() * cell.area();
  const double sa_with_topo    = surface_area<T>(view(elevation), cell, zscale, no_data(elevation));
  const double sa_diff         = sa_with_topo - sa_without_topo;
  const double sa_increase     = 100 * (sa_with_topo - sa_without_topo) / sa_without_topo;
  const double perim_len       = perimeter<T>(view(elevation), cell, no_data(elevation));

  std::cout << "Surface area with topography    = " << std::fixed << std::setprecision(10) << sa_with_topo << std::endl;

  std::cout << "Surface area without topography = " << std::fixed << std::setprecision(10) << sa_without_topo
            << std::endl;

  std::cout << "Surface area from topography    = " << std::fixed << std::setprecision(10) << sa_diff << std::endl;

  std::cout << "Surface area increase           = " << std::fixed << std::setprecision(10) << sa_increase << " %"
            << std::endl;

  std::cout << "Perimeter                       = " << std::fixed << std::setprecision(10) << perim_len << std::endl;

  std::cout << "Units                           = " << "Input units squared" << std::endl;

  return 0;
}

#include "router.hpp"

int main(int argc, char** argv) {
  std::string analysis = print_richdem_header(argc, argv);

  if (argc != 3) {
    std::cerr << "Calculate the surface area of a DEM accounting for topography." << std::endl;
    std::cerr << argv[0] << " <Input> <z-scale>" << std::endl;
    std::cerr << "\t<z-scale> - All elevations are multiplied by the z-scale prior to calculation." << std::endl;
    return -1;
  }

  return perform_algorithm(argv[1], std::stod(argv[2]), analysis);
}
