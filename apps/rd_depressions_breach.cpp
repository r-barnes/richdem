#include <richdem/common/array2d.hpp>
#include <richdem/common/version.hpp>
#include <richdem/interface.hpp>
#include <richdem/io/raster.hpp>

#include <iostream>
#include <optional>
#include <string>

#include "views.hpp"

using namespace richdem;

struct Limits {
  uint32_t length;
  double depth;
};

template <class T>
int perform_algorithm(std::string outputname, std::optional<Limits> limits, std::string analysis, Raster<T> raster) {
  auto& dem = raster.grid;

  if (limits) {
    breach_depressions_selective<T>(view(dem), view(dem), limits->length, limits->depth, no_data(dem));
  } else {
    breach_depressions<T>(view(dem), view(dem), no_data(dem));
  }

  write_raster(outputname, dem, raster.meta, analysis);

  return 0;
}

#include "router.hpp"

int main(int argc, char** argv) {
  std::string analysis = print_richdem_header(argc, argv);

  if (argc != 3 && argc != 5) {
    std::cerr << "Eliminate depressions by breaching them." << std::endl;
    std::cerr << argv[0] << " <Input> <Output name> [<Max Path Length> <Max Depth>]" << std::endl;
    std::cerr << "\tIf limits are given, depressions which would exceed them aren't breached." << std::endl;
    std::cerr << "\tUse rd_depressions_flood.exe on the output to fill them." << std::endl;
    std::cerr << "\t<Max Path Length>  - Integer [0, Inf): How many cells long a breach path can be" << std::endl;
    std::cerr << "\t<Max Depth>        - Float [0, Inf): How deep a breach path can be" << std::endl;
    return -1;
  }

  std::optional<Limits> limits;
  if (argc == 5) {
    limits = Limits{static_cast<uint32_t>(std::stoul(argv[3])), std::stod(argv[4])};
  }

  return perform_algorithm(argv[1], argv[2], limits, analysis);
}
