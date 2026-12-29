#include <richdem/common/array2d.hpp>
#include <richdem/common/version.hpp>
#include <richdem/io/raster.hpp>
#include <richdem/ui/cli_options.hpp>

#include <cstdlib>
#include <iostream>
#include <stdexcept>
#include <string>
using namespace richdem;

template <class T>
int perform_algorithm(std::string outname, std::string analysis, Raster<T> raster) {
  const int taudem_to_richdem[9] = {0, 5, 4, 3, 2, 1, 8, 7, 6};
  auto& inp                      = raster.grid;
  for (int y = 0; y < inp.height(); y++)
    for (int x = 0; x < inp.width(); x++)
      if (!inp.is_no_data(x, y)) {
        if (!(0 <= inp(x, y) && inp(x, y) <= 8)) {
          throw std::runtime_error("Invalid flow direction '" + std::to_string(inp(x, y)) + "' found!");
        }
        inp(x, y) = taudem_to_richdem[(int)inp(x, y)];
      }
  write_raster(outname, inp, raster.meta, analysis);

  return 0;
}

#include "router.hpp"

int main(int argc, char** argv) {
  CLI::App app("Convert D8 flow directions from the convention of TauDEM to that of RichDEM");

  std::string input;
  std::string output;
  app.add_option("input", input, "D8 flow directions in the convention of TauDEM")->required();
  app.add_option("output", output, "D8 flow directions in the convention of RichDEM")->required();
  CLI11_PARSE(app, argc, argv);

  const std::string analysis = print_richdem_header(argc, argv);

  return perform_algorithm(input, output, analysis);
}
