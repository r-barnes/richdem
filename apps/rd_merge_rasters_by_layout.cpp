#include <richdem/common/array2d.hpp>
#include <richdem/common/layoutfile.hpp>
#include <richdem/common/constants.hpp>
#include <richdem/common/timer.hpp>
#include <richdem/tiled/a2array2d.hpp>

#include <csignal>
#include <iomanip>
#include <iostream>
#include <queue>
#include <stdexcept>
#include <unordered_set>
using namespace richdem;

template <class T>
void master(std::string layoutfile, int cachesize, std::string outputname, std::string flip_style) {
  Timer total_time;
  total_time.start();

  std::cerr << "Loading results..." << std::endl;
  A2Array2D<T> raster(layoutfile, cachesize);

  if (flip_style == "fliph" || flip_style == "fliphv") {
    raster.flipH = true;
  }
  if (flip_style == "flipv" || flip_style == "fliphv") {
    raster.flipV = true;
  }

  std::cerr << "Saving results..." << std::endl;

  raster.save_unified_gdal(outputname);

  total_time.stop();

  std::cerr << "Total time: " << total_time.accumulated() << "s (" << (total_time.accumulated() / 3600) << "hr)"
            << std::endl;

  std::cerr << "Evictions: " << raster.get_evictions() << std::endl;
}

int main(int argc, char** argv) {
  if (argc != 5) {
    std::cerr << "Syntax: " << argv[0] << " <Layout File> <Cache size> <Output File> <noflip/fliph/flipv/fliphv>"
              << std::endl;
    std::cerr << "\tor use 'table' for cache size" << std::endl;
    return -1;
  }
  auto file_type = peek_layout_type(argv[1]);

  if (argv[2] == std::string("table")) {
    int dtype_size = GDALGetDataTypeSizeBytes(file_type);
    int tile_size  = peek_layout_tile_size(argv[1]);
    for (int i = 2; i < 500; i++)
      std::cerr << std::setw(2) << i << "  " << (dtype_size * tile_size * i / 1000000.0) << " MB" << std::endl;
    return -1;
  }

  int cachesize = std::stoi(argv[2]);
  std::string output_filename(argv[3]);
  std::string flip_style(argv[4]);

  switch (file_type) {
    case GDT_Byte:
      master<uint8_t>(argv[1], cachesize, output_filename, flip_style);
      break;
    case GDT_UInt16:
      master<uint16_t>(argv[1], cachesize, output_filename, flip_style);
      break;
    case GDT_Int16:
      master<int16_t>(argv[1], cachesize, output_filename, flip_style);
      break;
    case GDT_UInt32:
      master<uint32_t>(argv[1], cachesize, output_filename, flip_style);
      break;
    case GDT_Int32:
      master<int32_t>(argv[1], cachesize, output_filename, flip_style);
      break;
    case GDT_Float32:
      master<float>(argv[1], cachesize, output_filename, flip_style);
      break;
    case GDT_Float64:
      master<double>(argv[1], cachesize, output_filename, flip_style);
      break;
    default:
      std::cerr << "Unrecognised data type!" << std::endl;
      return -1;
  }

  return 0;
}
