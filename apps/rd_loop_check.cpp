#include <richdem/common/array2d.hpp>
#include <richdem/common/version.hpp>
#include <richdem/interface.hpp>
#include <richdem/io/raster.hpp>
#include <richdem/ui/cli_options.hpp>

#include <iostream>
#include <string>

#include "views.hpp"
using namespace richdem;

template <class T>
int perform_algorithm(Raster<T> raster) {
  const auto& flowdirs = raster.grid;

  // This raises an error if flow goes in a loop
  Array2D<double> accum(flowdirs.width(), flowdirs.height());
  flow_accumulation_from_d8<T>(view(flowdirs), view(accum), no_data(flowdirs));

  std::cout << "m No loops found." << std::endl;

  return 0;
}

#include "router.hpp"

int main(int argc, char** argv) {
  CLI::App app("Determine whether D8 flow directions contain a loop");

  std::string input;
  app.add_option("input", input, "D8 flow directions")->required();
  CLI11_PARSE(app, argc, argv);

  print_richdem_header(argc, argv);

  return perform_algorithm(input);
}
