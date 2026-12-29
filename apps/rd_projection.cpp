#include <richdem/common/array2d.hpp>
#include <richdem/common/version.hpp>
#include <richdem/io/raster.hpp>

#include <iomanip>
#include <iostream>
using namespace richdem;

template <class T>
int perform_algorithm(std::string outputfile, std::string templatefile, std::string analysis, Raster<T> raster) {
  if (templatefile[0] == ':') {
    raster.meta.projection = templatefile.substr(1);  // Leave off the colon
  } else {
    const auto info        = read_raster_info(templatefile);
    raster.meta.projection = info.meta.projection;
  }

  write_raster(outputfile, raster.grid, raster.meta, analysis);

  return 0;
}

#include "router.hpp"

int main(int argc, char** argv) {
  std::string analysis = print_richdem_header(argc, argv);

  if (argc != 4) {
    std::cerr << "Alter a given raster's projection." << std::endl;
    std::cerr << "<New Projection> may be either" << std::endl;
    std::cerr << "  *A filename, in which case the projection is copied from the file." << std::endl;
    std::cerr << "  *A projection string, with a colon preceding it." << std::endl;
    std::cerr << argv[0] << " <Input file> <Output File> <New Projection>" << std::endl;
    return -1;
  }

  return perform_algorithm(std::string(argv[1]), std::string(argv[2]), std::string(argv[3]), analysis);
}
