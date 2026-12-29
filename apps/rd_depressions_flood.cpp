#include <richdem/common/array2d.hpp>
#include <richdem/common/version.hpp>
#include <richdem/interface.hpp>
#include <richdem/io/raster.hpp>

#include <cstdlib>
#include <iostream>
#include <string>

#include "views.hpp"

using namespace richdem;

template <class T>
int perform_algorithm(std::string outputname, uint32_t max_dep_size, std::string analysis, Raster<T> raster) {
  auto& dem = raster.grid;

  if (max_dep_size == 0) {
    fill_depressions<T>(view(dem), view(dem), no_data(dem));
  } else {
    fill_small_depressions<T>(view(dem), view(dem), max_dep_size, no_data(dem));
  }

  write_raster(outputname, dem, raster.meta, analysis);

  return 0;
}

#include "router.hpp"

int main(int argc, char** argv) {
  std::string analysis = print_richdem_header(argc, argv);

  if (argc != 4) {
    std::cerr << "Eliminate all depressions via flooding." << std::endl;
    std::cerr << argv[0] << " <Input> <Output name> <Maximum Depression Size>" << std::endl;
    std::cerr << "\t<Maximum Depression Size> - Depressions larger than this are not flooded." << std::endl;
    std::cerr << "                              Use `0` to flood all depressions.            " << std::endl;
    return -1;
  }

  uint32_t max_dep_size = std::stoul(argv[3]);

  return perform_algorithm(argv[1], argv[2], max_dep_size, analysis);
}
