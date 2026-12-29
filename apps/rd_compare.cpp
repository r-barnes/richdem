#include <richdem/common/array2d.hpp>
#include <richdem/common/version.hpp>
#include <richdem/io/raster.hpp>
#include <richdem/ui/cli_options.hpp>

#include <iomanip>
#include <iostream>
#include <string>
using namespace richdem;

template <typename T, typename U>
int perform_algorithm(const Raster<T>& ra, const Raster<U>& rb) {
  const auto& a = ra.grid;
  const auto& b = rb.grid;

  // Every type which can be read is exactly representable as a double. Comparing the
  // types directly would convert one of them: -1 would equal the greatest uint32_t.
  const auto same = [](const double x, const double y) { return Array2D<double>::same_value(x, y); };

  if (ra.meta.geotransform != rb.meta.geotransform) {
    std::cout << "Geotransforms differ." << std::endl;
  }
  if (a.has_no_data() != b.has_no_data() || (a.has_no_data() && !same(a.no_data(), b.no_data()))) {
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
    if (!same(a(i), b(i)) && !(a.is_no_data(i) && b.is_no_data(i))) {
      differs++;
    }

  std::cout << "Number of values which differ = " << differs << std::endl;

  return 0;
}

#include "router.hpp"

int main(int argc, char** argv) {
  CLI::App app(
      "Determine how two rasters differ in their geotransform, NoData value, projection, dimensions, and cells");

  std::string a;
  std::string b;
  app.add_option("a", a, "First raster")->required();
  app.add_option("b", b, "Second raster")->required();
  CLI11_PARSE(app, argc, argv);

  print_richdem_header(argc, argv);

  return perform_algorithm(a, b);
}
