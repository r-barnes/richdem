#include <richdem/common/array2d.hpp>
#include <richdem/common/version.hpp>
#include <richdem/interface.hpp>
#include <richdem/io/raster.hpp>
#include <richdem/ui/cli_options.hpp>

#include <cstdlib>
#include <iostream>
#include <string>

#include "views.hpp"

using namespace richdem;

template <class T>
int perform_algorithm(std::string analysis, Raster<T> raster) {
  if (has_depressions<T>(view(raster.grid), no_data(raster.grid))) {
    std::cout << "m Depressions found." << std::endl;
  } else {
    std::cout << "m No depressions found." << std::endl;
  }

  return 0;
}

#include "router.hpp"

int main(int argc, char** argv) {
  CLI::App app("Determine whether an elevation model has depressions");

  std::string input;
  app.add_option("input", input, "Elevation model")->required();
  CLI11_PARSE(app, argc, argv);

  const std::string analysis = print_richdem_header(argc, argv);

  return perform_algorithm(input, analysis);
}
