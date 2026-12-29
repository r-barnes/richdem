#include <richdem/common/array2d.hpp>
#include <richdem/common/version.hpp>
#include <richdem/interface.hpp>
#include <richdem/io/raster.hpp>

#include <iostream>

#include "views.hpp"
using namespace richdem;

template <class T>
int perform_algorithm(Raster<T> raster) {
  const auto& flowdirs = raster.grid;

  // This raises an error if flow goes in a loop
  Array2D<double> accum(flowdirs.width(), flowdirs.height());
  flow_accumulation_from_d8<T>(view(flowdirs), view(accum), no_data(flowdirs));

  std::cout << "m No loops found." << std::endl;

  return 0;
}

#include "router.hpp"

int main(int argc, char** argv) {
  std::string analysis = print_richdem_header(argc, argv);

  if (argc != 2) {
    std::cerr << "Determine whether D8 flow directions contain a loop." << std::endl;
    std::cerr << argv[0] << " <FILE>" << std::endl;
    return -1;
  }

  return perform_algorithm(std::string(argv[1]));
}
