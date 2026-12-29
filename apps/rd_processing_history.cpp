#include <richdem/common/array2d.hpp>
#include <richdem/common/version.hpp>
#include <richdem/io/raster.hpp>
#include <richdem/ui/cli_options.hpp>

#include <iomanip>
#include <iostream>
#include <string>
using namespace richdem;

int main(int argc, char** argv) try {
  CLI::App app("Display the processing history of a raster");

  std::string input;
  app.add_option("input", input, "Raster")->required();
  CLI11_PARSE(app, argc, argv);

  print_richdem_header(argc, argv);

  const auto info = read_raster_info(input);

  const auto history = info.meta.tags.find(PROCESSING_HISTORY_TAG);
  if (history != info.meta.tags.end()) {
    std::cout << history->second << std::endl;
  } else {
    std::cout << "No processing history!" << std::endl;
  }

  return 0;
} catch (const std::exception& e) {
  std::cerr << "Error: " << e.what() << std::endl;
  return -1;
}
