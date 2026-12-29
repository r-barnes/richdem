#include <richdem/common/array2d.hpp>
#include <richdem/common/version.hpp>
#include <richdem/io/raster.hpp>
#include <richdem/ui/cli_options.hpp>

#include <iomanip>
#include <iostream>
#include <string>
#include <unordered_map>
using namespace richdem;

template <class T>
int perform_algorithm(Raster<T> raster) {
  std::unordered_map<T, uint64_t> counts;
  uint64_t nans = 0;  // NaN isn't equal to itself, so it can't be a key

  for (unsigned int i = 0; i < raster.grid.size(); i++) {
    const T val = raster.grid(i);
    if (val != val) {
      nans++;
    } else {
      counts[val]++;
    }
  }

  // Unary plus causes 8-bit integers to be printed as numbers, rather than characters
  std::cout << "Nodata: ";
  if (raster.grid.has_no_data()) {
    std::cout << +raster.grid.no_data() << std::endl;
  } else {
    std::cout << "none" << std::endl;
  }

  for (const auto& x : counts)
    std::cout << std::setw(20) << +x.first << " " << std::setw(20) << x.second << "\n";
  if (nans > 0) {
    std::cout << std::setw(20) << "nan" << " " << std::setw(20) << nans << "\n";
  }

  return 0;
}

#include "router.hpp"

int main(int argc, char** argv) {
  CLI::App app("Count the number of cells which have each value");

  std::string input;
  app.add_option("input", input, "Raster")->required();
  CLI11_PARSE(app, argc, argv);

  print_richdem_header(argc, argv);

  return perform_algorithm(input);
}
