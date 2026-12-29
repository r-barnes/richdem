#include <richdem/common/Array2D.hpp>
#include <richdem/common/version.hpp>
#include <richdem/depressions/Barnes2014.hpp>
#include <richdem/io/raster.hpp>

#include <cstdlib>
#include <iostream>
#include <string>
using namespace richdem;

template <class T>
int perform_algorithm(std::string output, std::string analysis, Raster<T> raster) {
  Array2D<uint8_t> mask(raster.grid);

  pit_mask<Topology::D8>(raster.grid, mask);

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
