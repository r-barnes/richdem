#include <richdem/common/array2d.hpp>
#include <richdem/common/random.hpp>
#include <richdem/common/version.hpp>
#include <richdem/interface.hpp>
#include <richdem/io/raster.hpp>

#include <cstdlib>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

#include "views.hpp"
using namespace richdem;

template <class T>
int perform_algorithm(std::string output, int algorithm, float param, std::string analysis, Raster<T> raster) {
  const auto& dem = raster.grid;
  const auto nd   = no_data(dem);

  std::vector<float> props(9 * static_cast<size_t>(dem.size()));

  switch (algorithm) {
    case 1: flow_proportions_d8<T>(view(dem), props.data(), nd); break;
    case 2: flow_proportions_rho8<T>(view(dem), props.data(), nd, uniform_bits<uint64_t>()); break;
    case 3: flow_proportions_quinn<T>(view(dem), props.data(), nd); break;
    case 4: flow_proportions_holmgren<T>(view(dem), props.data(), param, nd); break;
    case 5: flow_proportions_freeman<T>(view(dem), props.data(), param, nd); break;
    case 6: flow_proportions_dinf<T>(view(dem), props.data(), nd); break;
    default: throw std::invalid_argument("Unrecognised algorithm!");
  }

  Array2D<double> accum(dem.width(), dem.height());
  accum.set_no_data(std::numeric_limits<double>::quiet_NaN());
  flow_accumulation(props.data(), view(accum));

  accum.scale(raster.meta.cell_size().area());

  write_raster(output, accum, raster.meta, analysis);

  return 0;
}

#include "router.hpp"

int main(int argc, char** argv) {
  std::string analysis = print_richdem_header(argc, argv);

  int algorithm = 0;
  float param   = 0;

  if (argc < 4 || argc > 5) {
    std::cerr << "Calculate flow accumulation in terms of upstream area" << std::endl;
    std::cerr << argv[0] << " <DEM file> <Output File> <Algorithm #> [Parameter]" << std::endl;
    std::cerr << "Algorithms:" << std::endl;
    std::cerr << " 1: D8     - O'Callaghan/Marks (1984)" << std::endl;
    std::cerr << " 2: Rho8   - Fairfield & Leymarie (1991)" << std::endl;
    std::cerr << " 3: MD8    - Quinn (1991)" << std::endl;
    std::cerr << " 4: MD8    - Holmgren (1994). Requires the parameter x. Suggested value: 4.0-6.0" << std::endl;
    std::cerr << " 5: MD8    - Freeman (1991). Requires the parameter p. Suggested value: 1.1" << std::endl;
    std::cerr << " 6: D∞     - Tarboton (1997)" << std::endl;
    return -1;
  }

  algorithm = std::stoi(argv[3]);

  switch (algorithm) {
    case 4:
    case 5:
      if (argc != 5) {
        std::cerr << "Parameter value is required!" << std::endl;
        return -1;
      } else {
        param = std::stof(argv[4]);
      }
  }

  return perform_algorithm(std::string(argv[1]), std::string(argv[2]), algorithm, param, analysis);
}
