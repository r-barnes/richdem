#include <richdem/common/array2d.hpp>
#include <richdem/common/version.hpp>
#include <richdem/io/raster.hpp>

#include <iomanip>
#include <iostream>
using namespace richdem;

template <class T>
int perform_algorithm(std::string flip, Raster<T> raster) {
  bool flipH = false;  // TODO
  bool flipV = false;

  if (flip == "fliph") {
    flipH = true;
  } else if (flip == "flipv") {
    flipV = true;
  } else if (flip == "fliphv") {
    flipH = flipV = true;
  } else if (flip != "noflip") {
    std::cerr << "Unrecognised flip directive." << std::endl;
    return -1;
  }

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
      std::cout << std::setw(6) << std::setprecision(2) << (int)raster.grid(x, y) << " ";
    std::cout << "\n";
  }

  return 0;
}

#include "router.hpp"

int main(int argc, char** argv) {
  std::string analysis = print_richdem_header(argc, argv);

  if (argc != 3) {
    std::cerr << "Print a raster to the terminal." << std::endl;
    std::cerr << argv[0] << " <Input file> <noflip/fliph/flipv/fliphv>" << std::endl;
    return -1;
  }

  perform_algorithm(argv[1], argv[2]);

  return 0;
}
