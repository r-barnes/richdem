#include <richdem/common/array2d.hpp>
#include <richdem/common/gdal.hpp>
#include <richdem/common/version.hpp>
#include <richdem/depressions/depression_hierarchy.hpp>
#include <richdem/io/raster.hpp>

#include <iostream>
#include <stdexcept>
#include <string>

namespace rd = richdem;
namespace dh = richdem::dephier;

// TODO: Build this on ocean_from_edge() and depression_hierarchy() from
// richdem/interface.hpp. Note that this program treats cells whose elevation equals
// the ocean level as ocean wherever they are, whereas ocean_from_edge() includes
// everything at or below that level, but only if it's connected to the edge.
int main(int argc, char** argv) {
  const std::string analysis = rd::print_richdem_header(argc, argv);

  if (argc != 4) {
    std::cout << "Syntax: " << argv[0] << " <Input> <Output Prefix> <Ocean Level>" << std::endl;
    return -1;
  }

  const std::string in_name  = argv[1];
  const std::string out_name = argv[2];
  const float ocean_level    = std::stod(argv[3]);

  std::cout << "m Processing    = " << argv[1] << std::endl;
  std::cout << "m Output prefix = " << argv[2] << std::endl;
  std::cout << "m Ocean level   = " << argv[3] << std::endl;

  rd::Timer timer_io;
  timer_io.start();
  const auto raster = rd::read_raster<float>(in_name);
  const auto& topo  = raster.grid;
  timer_io.stop();

  std::cout << "m Data width  = " << topo.width() << std::endl;
  std::cout << "m Data height = " << topo.height() << std::endl;
  std::cout << "m Data cells  = " << topo.num_data_cells() << std::endl;

  rd::Array2D<dh::dh_label_t> label(topo.width(), topo.height(), dh::NO_DEP);     // No cells are part of a depression
  rd::Array2D<rd::flowdir_t> flowdirs(topo.width(), topo.height(), rd::NO_FLOW);  // No cells flow anywhere

// Label the ocean cells. This is a precondition for using
//`get_depression_hierarchy()`.
#pragma omp parallel for
  for (unsigned int i = 0; i < label.size(); i++) {
    // Ocean Level is assumed to be lower than any other cells (even Death Valley)
    if (topo.is_no_data(i) || topo(i) == ocean_level) {
      label(i) = dh::OCEAN;
    }
  }

  // Generate flow directions, label all the depressions, and get the hierarchy
  // connecting them
  auto deps = dh::get_depression_hierarchy<float, rd::Topology::D8>(topo, label, flowdirs);

  timer_io.start();

  // GraphViz dot-style output for drawing depression hierarchy graphs.
  {
    std::ofstream fgraph(out_name + "-graph.csv");
    fgraph << "parent,child,oceanlink\n";
    for (unsigned int i = 1; i < deps.size(); i++) {
      fgraph << deps[i].parent << "," << i << ",";
      // Is it an ocean link?
      fgraph << (deps[i].parent != dh::NO_VALUE && (deps[i].parent == dh::OCEAN || !(deps[deps[i].parent].lchild == i ||
                                                                                     deps[deps[i].parent].rchild == i)))
             << "\n";
    }
  }

  rd::write_raster(out_name + "-label.tif", label, raster.meta, analysis);

  timer_io.stop();

  std::cout << "Finished" << std::endl;
  std::cout << "IO time   = " << timer_io.accumulated() << " s" << std::endl;

  return 0;
}
