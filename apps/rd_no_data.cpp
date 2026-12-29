#include <richdem/common/array2d.hpp>
#include <richdem/common/version.hpp>
#include <richdem/io/raster.hpp>

#include <cstdlib>
#include <iostream>
#include <string>
using namespace richdem;

template <class T>
int perform_algorithm(std::string outname, char* nodata, std::string analysis, Raster<T> raster) {
  raster.grid.set_no_data(static_cast<T>(std::stod(nodata)));
  write_raster(outname, raster.grid, raster.meta, analysis);
  return 0;
}

#include "router.hpp"

int main(int argc, char** argv) {
  std::string analysis = print_richdem_header(argc, argv);

  if (argc != 2 && argc != 4) {
    std::cerr << "Get or set a raster's NoData value." << std::endl;
    std::cerr << argv[0] << " <Input>" << std::endl;
    std::cerr << argv[0] << " <Input> <Output name> <NoData>" << std::endl;
    return -1;
  }

  if (argc == 2) {
    const auto info = read_raster_info(argv[1]);
    std::cout << (info.no_data ? std::to_string(*info.no_data) : "none") << std::endl;
  } else {
    return perform_algorithm(std::string(argv[1]), argv[2], argv[3], analysis);
  }

  return 0;
}
