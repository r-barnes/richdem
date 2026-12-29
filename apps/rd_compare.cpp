#include <richdem/common/array2d.hpp>
#include <richdem/common/version.hpp>
#include <richdem/io/raster.hpp>
#include <richdem/ui/cli_options.hpp>

#include <algorithm>
#include <cmath>
#include <cstdint>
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

  bool differs      = false;
  const auto report = [&](const std::string& message) {
    differs = true;
    std::cout << message << std::endl;
  };

  if (ra.meta.geotransform != rb.meta.geotransform) {
    report("Geotransforms differ");
  }
  if (a.has_no_data() != b.has_no_data() || (a.has_no_data() && !same(a.no_data(), b.no_data()))) {
    report("NoData values differ");
  }
  if (ra.meta.projection != rb.meta.projection) {
    report("Projections differ");
  }
  if (a.width() != b.width() || a.height() != b.height()) {
    report("Dimensions differ");
    return 1;
  }

  // NaN cells are NoData even if they aren't marked as such
  const auto missing = [](const auto& grid, const uint64_t i) {
    return grid.is_no_data(i) || std::isnan(static_cast<double>(grid(i)));
  };

  // Calls `f` with the difference between each pair of cells which both have data
  const auto for_each_difference = [&](const auto& f) {
    for (uint64_t i = 0; i < a.size(); i++) {
      if (!missing(a, i) && !missing(b, i)) {
        // Infinite cells which are equal would have a difference of NaN
        f(same(a(i), b(i)) ? 0 : std::abs(static_cast<double>(a(i)) - static_cast<double>(b(i))));
      }
    }
  };

  uint64_t count = 0;
  for (uint64_t i = 0; i < a.size(); i++) {
    if (missing(a, i) != missing(b, i)) {
      count++;
    }
  }
  uint64_t compared = 0;
  double greatest   = 0;
  for_each_difference([&](const double diff) {
    compared++;
    count += diff > 0;
    greatest = std::max(greatest, diff);
  });

  std::cout << "Number of cells which differ = " << count << std::endl;
  if (compared > 0) {
    // Scale the differences so that squaring or summing them can't overflow or underflow
    const double scale = 0 < greatest && std::isfinite(greatest) ? greatest : 1;
    double sum         = 0;
    double squares     = 0;
    for_each_difference([&](const double diff) {
      sum += diff / scale;
      squares += (diff / scale) * (diff / scale);
    });
    std::cout << "Greatest difference = " << greatest << std::endl;
    std::cout << "Mean difference = " << scale * (sum / compared) << std::endl;
    std::cout << "RMS difference = " << scale * std::sqrt(squares / compared) << std::endl;
  }

  return differs || count > 0;
}

#include "router.hpp"

int main(int argc, char** argv) {
  CLI::App app(
      "Determine how two rasters differ in their geotransform, NoData value, projection, dimensions, and cells");

  std::string a;
  std::string b;
  app.add_option("a", a, "First raster")->required();
  app.add_option("b", b, "Second raster")->required();
  app.footer("The exit status is 0 if they're the same and 1 if they differ.");

  CLI11_PARSE(app, argc, argv);

  print_richdem_header(argc, argv);

  return perform_algorithm(a, b);
}
