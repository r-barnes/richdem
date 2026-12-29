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
int perform_algorithm(std::string output_prefix, std::string analysis, Raster<T> raster) {
  auto& dem = raster.grid;

  fill_depressions<T>(view(dem), view(dem), no_data(dem));

  Array2D<uint8_t> flowdirs(dem.width(), dem.height());
  flowdirs.set_no_data(FLOWDIR_NO_DATA);
  flow_directions_d8<T>(view(dem), view(flowdirs), no_data(dem));

  write_raster(output_prefix + "-flowdirs.tif", flowdirs, raster.meta, analysis);

  return 0;
}

#include "router.hpp"

int main(int argc, char** argv) {
  std::string analysis = print_richdem_header(argc, argv);

  if (argc != 3) {
    std::cerr << argv[0] << " <INPUT> <OUTPUT_PREFIX>" << std::endl;
    return -1;
  }

  return perform_algorithm(argv[1], argv[2], analysis);
}
