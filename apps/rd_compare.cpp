#include <richdem/common/array2d.hpp>
#include <richdem/common/version.hpp>
#include <richdem/io/raster.hpp>

#include <iomanip>
#include <iostream>
using namespace richdem;

template <typename T, typename U>
int perform_algorithm(const Raster<T>& ra, const Raster<U>& rb) {
  const auto& a = ra.grid;
  const auto& b = rb.grid;

  if (ra.meta.geotransform != rb.meta.geotransform) {
    std::cout << "Geotransforms differ." << std::endl;
  }
  if (a.has_no_data() != b.has_no_data() || (a.has_no_data() && !a.is_no_data_value(b.no_data()))) {
    std::cout << "NoData values differ." << std::endl;
  }
  if (ra.meta.projection != rb.meta.projection) {
    std::cout << "Projections differ." << std::endl;
  }
  if (a.width() != b.width()) {
    std::cout << "Widths differ." << std::endl;
  }
  if (a.height() != b.height()) {
    std::cout << "Heights differ." << std::endl;
  }

  if (a.width() != b.width() || a.height() != b.height()) {
    return 0;
  }

  uint64_t differs = 0;
  for (uint64_t i = 0; i < a.size(); i++)
    if (a(i) != b(i) && !(a.is_no_data(i) && b.is_no_data(i))) {
      differs++;
    }

  std::cout << "Number of values which differ = " << differs << std::endl;

  return 0;
}

#include "router.hpp"

int main(int argc, char** argv) {
  std::string analysis = print_richdem_header(argc, argv);

  if (argc != 3) {
    std::cerr << "Determine whether, and in what ways, two rasters differ. Geotransform, NoData, Projection, Width, "
                 "Height, and all data values are checked."
              << std::endl;
    std::cerr << argv[0] << " <Input File A> <Input File B>" << std::endl;
    return -1;
  }

  perform_algorithm(argv[1], argv[2]);

  return 0;
}
