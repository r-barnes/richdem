#include <richdem/common/array2d.hpp>
#include <richdem/common/version.hpp>
#include <richdem/io/raster.hpp>
#include <richdem/ui/cli_options.hpp>

#include <iomanip>
#include <iostream>
#include <string>
#include <vector>
using namespace richdem;

template <class T>
int perform_algorithm(int minx, int maxx, int miny, int maxy, bool flipV, bool flipH, Raster<T> raster) {
  auto& inp     = raster.grid;
  const auto gt = raster.meta.geotransform.value_or(std::array<double, 6>{{0, 1, 0, 0, 0, -1}});

  const int fwidth = 10;

  int cx = -1;
  int cy = -1;

  if (gt[1] < 0) {
    flipH = !flipH;
  }
  if (gt[5] > 0) {
    flipV = !flipV;
  }

  if (flipV) {
    inp.flip_vert();
  }
  if (flipH) {
    inp.flip_horz();
  }

  if (maxy == -1) {
    cx         = minx;
    cy         = maxx;
    int radius = miny;
    minx       = std::max(cx - radius, 0);
    maxx       = std::min<int64_t>(cx + radius, inp.width() - 1);
    miny       = std::max(cy - radius, 0);
    maxy       = std::min<int64_t>(cy + radius, inp.height() - 1);
  }

  if (minx > maxx) {
    throw std::runtime_error("MinX must be smaller than MaxX!");
  }

  if (miny > maxy) {
    throw std::runtime_error("MinY must be smaller than MaxY!");
  }

  std::cout << std::setw(fwidth) << " ";
  for (int x = minx; x <= maxx; x++)
    std::cout << std::setw(fwidth) << x;
  std::cout << std::endl;

  for (int y = miny; y <= maxy; y++) {
    std::cout << std::setw(fwidth) << y;
    for (int x = minx; x <= maxx; x++) {
      if (cx == x && cy == y) {
        std::cout << "\033[92;1;4m";
      }

      if (native_type_to_gdal<T>() == GDT_Byte) {
        std::cout << std::setw(10) << (int)inp(x, y);
      } else {
        std::cout << std::setw(10) << inp(x, y);
      }

      if (cx == x && cy == y) {
        std::cout << "\033[39;21;24;22m";
      }
    }
    std::cout << std::endl;
  }

  return 0;
}

#include "router.hpp"

int main(int argc, char** argv) {
  CLI::App app("Print part of a raster to the terminal");

  std::string input;
  app.add_option("input", input, "Raster")->required();
  std::vector<int> region;
  app.add_option("region", region, "Either <Center X> <Center Y> <Radius> or <Min X> <Max X> <Min Y> <Max Y>")
      ->required()
      ->expected(3, 4)
      ->check(CLI::NonNegativeNumber);
  bool flipH = false;
  bool flipV = false;
  app.add_flag("-H,--flipH", flipH, "Flip the raster horizontally");
  app.add_flag("-V,--flipV", flipV, "Flip the raster vertically");

  CLI11_PARSE(app, argc, argv);

  print_richdem_header(argc, argv);

  return perform_algorithm(input, region[0], region[1], region[2], region.size() == 4 ? region[3] : -1, flipV, flipH);
}
