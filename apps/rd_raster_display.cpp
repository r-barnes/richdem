#include <richdem/common/array2d.hpp>
#include <richdem/common/version.hpp>
#include <richdem/io/raster.hpp>
#include <richdem/ui/cli_options.hpp>

#include <iomanip>
#include <iostream>
#include <string>
#include <type_traits>
using namespace richdem;

template <class T>
int perform_algorithm(bool flipH, bool flipV, Raster<T> raster) {
  const auto gt = raster.meta.geotransform.value_or(std::array<double, 6>{0, 1, 0, 0, 0, -1});

  std::cerr << "Geotransform: ";
  for (auto const x : gt)
    std::cerr << std::setw(6) << std::setprecision(2) << x << " ";
  std::cerr << std::endl;

  // Flip tiles if the geotransform demands it
  if ((gt[1] < 0) ^ flipH) {
    raster.grid.flip_horz();
  }
  if ((gt[5] > 0) ^ flipV) {
    raster.grid.flip_vert();
  }

  raster.grid.print_stamp(5);

  for (int y = 0; y < raster.grid.height(); y++) {
    for (int x = 0; x < raster.grid.width(); x++)
      // Unary plus causes 8-bit integers to be printed as numbers, rather than characters
      std::cout << std::setw(std::is_integral_v<T> ? 6 : 10) << +raster.grid(x, y) << " ";
    std::cout << "\n";
  }

  return 0;
}

#include "router.hpp"

int main(int argc, char** argv) {
  CLI::App app("Print a raster to the terminal");

  std::string input;
  app.add_option("input", input, "Raster")->required();
  bool flipH = false;
  bool flipV = false;
  app.add_flag("-H,--flipH", flipH, "Flip the raster horizontally");
  app.add_flag("-V,--flipV", flipV, "Flip the raster vertically");

  CLI11_PARSE(app, argc, argv);

  print_richdem_header(argc, argv);

  return perform_algorithm(input, flipH, flipV);
}
