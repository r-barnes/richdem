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
int perform_algorithm(std::string outputfile, std::vector<std::string> values, std::string analysis, Raster<T> raster) {
  auto gt = raster.meta.geotransform.value_or(std::array<double, 6>{{0, 1, 0, 0, 0, -1}});

  for (size_t i = 0; i < gt.size(); i++) {
    if (values.at(i) != "x") {
      gt[i] = std::stod(values[i]);
    }
  }

  raster.meta.geotransform = gt;

  write_raster(outputfile, raster.grid, raster.meta, analysis);

  return 0;
}

#include "router.hpp"

int main(int argc, char** argv) try {
  CLI::App app("Display the geotransform of a raster or, if an output is given, change it");

  std::string input;
  std::string output;
  std::vector<std::string> values;
  app.add_option("input", input, "Raster")->required();
  const auto output_option = app.add_option("output", output, "Raster with the new geotransform");
  const auto values_option =
      app.add_option("values", values, "Six values, in GDAL's order. Use x for those which shouldn't change")
          ->expected(6);
  output_option->needs(values_option);

  CLI11_PARSE(app, argc, argv);

  const std::string analysis = print_richdem_header(argc, argv);

  if (output.empty()) {
    const auto info = read_raster_info(input);
    std::cout << "Geotransform: ";
    if (info.meta.geotransform) {
      for (auto v : *info.meta.geotransform) {
        std::cout << std::setw(10) << v << " ";
      }
    } else {
      std::cout << "none";
    }
    std::cout << std::endl;
    std::cout << "Width:  " << info.width << std::endl;
    std::cout << "Height: " << info.height << std::endl;
    std::cout << std::endl;
    return 0;
  }

  return perform_algorithm(input, output, values, analysis);
} catch (const std::exception& e) {
  std::cerr << "Error: " << e.what() << std::endl;
  return -1;
}
