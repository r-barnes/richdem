#include <richdem/common/Array2D.hpp>
#include <richdem/common/version.hpp>
#include <richdem/depressions/Barnes2014.hpp>
#include <richdem/io/raster.hpp>

#include <cstdlib>
#include <iostream>
#include <string>

using namespace richdem;

template <class T>
int PerformAlgorithm(std::string analysis, Raster<T> raster) {
  if (HasDepressions<Topology::D8>(raster.grid)) {
    std::cout << "m Depressions found." << std::endl;
  } else {
    std::cout << "m No depressions found." << std::endl;
  }

  return 0;
}

#include "router.hpp"

int main(int argc, char** argv) {
  std::string analysis = PrintRichdemHeader(argc, argv);

  if (argc != 2) {
    std::cerr << argv[0] << " <Input>" << std::endl;
    return -1;
  }

  return PerformAlgorithm(argv[1], analysis);
}
