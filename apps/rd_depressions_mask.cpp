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
int perform_algorithm(std::string output, std::string analysis, Raster<T> raster) {
  const auto& dem = raster.grid;

  // Depressions consist of those cells which are raised by filling
  Array2D<T> filled(dem);
  fill_depressions<T>(view(dem), view(filled), no_data(dem));

  Array2D<uint8_t> mask(dem.width(), dem.height());
  mask.set_no_data(3);
  for (unsigned int i = 0; i < dem.size(); i++) {
    mask(i) = dem.is_no_data(i) ? mask.no_data() : (filled(i) > dem(i));
  }

  write_raster(output, mask, raster.meta, analysis);

  return 0;
}

#include "router.hpp"

int main(int argc, char** argv) {
  std::string analysis = print_richdem_header(argc, argv);

  if (argc != 3) {
    std::cerr
        << "Return a raster in which 1 indicates depressions, 0 indicates non-depressions, and 3 indicates NoData."
        << std::endl;
    std::cerr << argv[0] << " <Input> <Output>" << std::endl;
    return -1;
  }

  return perform_algorithm(std::string(argv[1]), std::string(argv[2]), analysis);
}
