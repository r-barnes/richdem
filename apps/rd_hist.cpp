#include <richdem/common/Array2D.hpp>
#include <richdem/common/version.hpp>
#include <richdem/io/raster.hpp>

#include <iomanip>
#include <iostream>
#include <unordered_map>
using namespace richdem;

template <class T>
int perform_algorithm(Raster<T> raster) {
  std::unordered_map<T, int> counts;

  for (unsigned int i = 0; i < raster.grid.size(); i++)
    counts[raster.grid(i)]++;

  std::cout << "Nodata: " << (int)raster.grid.no_data() << std::endl;

  for (const auto& x : counts)
    std::cout << std::setw(20) << x.first << " " << std::setw(20) << x.second << "\n";

  return 0;
}

#include "router.hpp"

int main(int argc, char** argv) {
  std::string analysis = print_richdem_header(argc, argv);

  if (argc != 2) {
    std::cerr << argv[0] << " <Flowdirs input file>" << std::endl;
    return -1;
  }

  perform_algorithm(std::string(argv[1]));

  return 0;
}
