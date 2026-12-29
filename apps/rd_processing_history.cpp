#include <richdem/common/array2d.hpp>
#include <richdem/common/version.hpp>
#include <richdem/io/raster.hpp>

#include <iomanip>
#include <iostream>
using namespace richdem;

int main(int argc, char** argv) {
  std::string analysis = print_richdem_header(argc, argv);

  if (argc != 2) {
    std::cerr << "Display the processing history of this raster." << std::endl;
    std::cerr << argv[0] << " <Raster>" << std::endl;
    return -1;
  }

  const auto info = read_raster_info(argv[1]);

  const auto history = info.meta.tags.find(PROCESSING_HISTORY_TAG);
  if (history != info.meta.tags.end()) {
    std::cout << history->second << std::endl;
  } else {
    std::cout << "No processing history!" << std::endl;
  }

  return 0;
}
