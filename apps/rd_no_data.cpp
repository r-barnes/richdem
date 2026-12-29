#include <richdem/common/array2d.hpp>
#include <richdem/common/version.hpp>
#include <richdem/io/raster.hpp>
#include <richdem/ui/cli_options.hpp>

#include <cstdlib>
#include <iostream>
#include <string>
using namespace richdem;

template <class T>
int perform_algorithm(std::string outname, std::string nodata, std::string analysis, Raster<T> raster) {
  const auto value = to_no_data<T>(std::stod(nodata));
  if (!value) {
    throw std::invalid_argument("The cells of this raster can't hold a NoData value of " + nodata + "!");
  }
  raster.grid.set_no_data(*value);
  write_raster(outname, raster.grid, raster.meta, analysis);
  return 0;
}

#include "router.hpp"

int main(int argc, char** argv) try {
  CLI::App app("Display the NoData value of a raster or, if an output is given, change it. Cells are unaffected.");

  std::string input;
  std::string output;
  std::string value;
  app.add_option("input", input, "Raster")->required();
  const auto output_option = app.add_option("output", output, "Raster with the new NoData value");
  const auto value_option  = app.add_option("value", value, "NoData value of the output");
  output_option->needs(value_option);

  CLI11_PARSE(app, argc, argv);

  const std::string analysis = print_richdem_header(argc, argv);

  if (output.empty()) {
    const auto info = read_raster_info(input);
    std::cout << (info.no_data ? std::to_string(*info.no_data) : "none") << std::endl;
    return 0;
  }

  return perform_algorithm(input, output, value, analysis);
} catch (const std::exception& e) {
  std::cerr << "Error: " << e.what() << std::endl;
  return -1;
}
