#include <richdem/common/Array2D.hpp>
#include <richdem/common/version.hpp>
#include <richdem/io/raster.hpp>

#include <iomanip>
#include <iostream>
using namespace richdem;

template <class T>
int perform_algorithm(
    std::string outputfile,
    std::string geo1,
    std::string geo2,
    std::string geo3,
    std::string geo4,
    std::string geo5,
    std::string geo6,
    std::string analysis,
    Raster<T> raster) {
  auto gt = raster.meta.geotransform.value_or(std::array<double, 6>{0, 1, 0, 0, 0, -1});

  if (geo1 != "x") {
    gt[0] = std::stod(geo1);
  }
  if (geo2 != "x") {
    gt[1] = std::stod(geo2);
  }
  if (geo3 != "x") {
    gt[2] = std::stod(geo3);
  }
  if (geo4 != "x") {
    gt[3] = std::stod(geo4);
  }
  if (geo5 != "x") {
    gt[4] = std::stod(geo5);
  }
  if (geo6 != "x") {
    gt[5] = std::stod(geo6);
  }

  raster.meta.geotransform = gt;

  write_raster(outputfile, raster.grid, raster.meta, analysis);

  return 0;
}

#include "router.hpp"

int main(int argc, char** argv) {
  std::string analysis = print_richdem_header(argc, argv);

  if (argc == 2) {
    const auto info = read_raster_info(argv[1]);
    std::cout << "Geotransform: ";
    if (info.meta.geotransform) {
      for (auto v : *info.meta.geotransform)
        std::cout << std::setw(10) << v << " ";
    } else {
      std::cout << "none";
    }
    std::cout << std::endl;
    std::cout << "Width:  " << info.width << std::endl;
    std::cout << "Height: " << info.height << std::endl;
    std::cout << std::endl;
    return 0;
  }

  if (argc != 9) {
    std::cerr << "Display or set the geotransform of a raster." << std::endl;
    std::cerr << argv[0] << " <Display geotransform of this file>" << std::endl;
    std::cerr << argv[0] << " <Input file> <Output File> <Geo1> <Geo2> <Geo3> <Geo4> <Geo5> <Geo6>" << std::endl;
    return -1;
  }

  perform_algorithm(
      std::string(argv[1]),
      std::string(argv[2]),
      std::string(argv[3]),
      std::string(argv[4]),
      std::string(argv[5]),
      std::string(argv[6]),
      std::string(argv[7]),
      std::string(argv[8]),
      analysis);

  return 0;
}
