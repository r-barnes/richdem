#include <richdem/common/array2d.hpp>
#include <richdem/common/gdal.hpp>
#include <richdem/common/version.hpp>
#include <richdem/depressions/fill_spill_merge.hpp>
#include <richdem/io/raster.hpp>
#include <richdem/misc/misc_methods.hpp>
#include <richdem/ui/cli_options.hpp>

#include <filesystem>
#include <iostream>
#include <stdexcept>
#include <string>

namespace rd = richdem;
namespace dh = richdem::dephier;

// TODO: Build this on ocean_from_edge(), depression_hierarchy(), and
// fill_spill_merge() from richdem/interface.hpp. Note that this program only treats
// cells whose elevation equals the ocean level as ocean, whereas ocean_from_edge()
// includes everything at or below that level.
// TODO: NoData cells are 0 in both outputs, rather than NoData.
int main(int argc, char** argv) {
  CLI::App app("Fill-Spill-Merge Example Program");

  std::string topography_filename;
  std::string output_prefix;
  std::string save_dh_filename;
  double surface_water_level = std::numeric_limits<double>::quiet_NaN();
  std::string surface_water_filename;
  double ocean_level;

  size_t num;
  size_t len;
  app.add_option("topography", topography_filename, "Topography to run FSM on")->required();
  app.add_option("output", output_prefix, "Path of GeoTiff output file")->required();
  const auto swl_ptr = app.add_option("--swl", surface_water_level, "Surface water level as a numeric constant");
  app.add_option("--swf", surface_water_filename, "File containing surface water levels")->excludes(swl_ptr);
  app.add_option("ocean_level", ocean_level, "Elevation of the ocean")->required();
  app.add_option(
      "--save_dh",
      save_dh_filename,
      "Filename where you would like the depression hierarchy to be saved for reuse (optional, requires Boost). If the "
      "file is present, DH is loaded from it; otherwise, DH is saved to it.");

  CLI11_PARSE(app, argc, argv);

  const std::string analysis = rd::print_richdem_header(argc, argv);

  std::cout << "m Input DEM           = " << topography_filename << std::endl;
  std::cout << "m Output prefix       = " << output_prefix << std::endl;
  std::cout << "m Surface water level = " << surface_water_level << std::endl;
  std::cout << "m Surface water file  = " << surface_water_filename << std::endl;
  std::cout << "m Ocean level         = " << ocean_level << std::endl;

  std::cout << "p Reading topography..." << std::endl;
  rd::Timer timer_io;
  timer_io.start();
  const auto raster = rd::read_raster<double>(topography_filename);
  const auto& topo  = raster.grid;
  timer_io.stop();

  std::cout << "m Data width  = " << topo.width() << std::endl;
  std::cout << "m Data height = " << topo.height() << std::endl;
  std::cout << "m Data cells  = " << topo.num_data_cells() << std::endl;

  rd::Array2D<double> wtd;
  if (surface_water_filename.empty()) {
    // All cells have the same amount of water
    wtd = rd::Array2D<double>(topo, surface_water_level);
  } else {
    wtd = rd::read_raster<double>(surface_water_filename).grid;
    if (wtd.width() != topo.width() || wtd.height() != topo.height()) {
      throw std::runtime_error("The surface water and topography must have the same dimensions!");
    }
  }

  rd::Array2D<dh::dh_label_t> label(topo.width(), topo.height(), dh::NO_DEP);     // No cells are part of a depression
  rd::Array2D<rd::flowdir_t> flowdirs(topo.width(), topo.height(), rd::NO_FLOW);  // No cells flow anywhere

  if (topo.has_no_data()) {
    wtd.set_no_data(topo.no_data());
  } else {
    wtd.clear_no_data();
  }

  // Label the ocean cells. This is a precondition for using
  //`get_depression_hierarchy()`.
  std::cout << "p Performing bucket fill..." << std::endl;
  rd::bucket_fill_from_edges<rd::Topology::D8>(topo, label, ocean_level, dh::OCEAN);

// Make NoData cells also ocean cells. Ocean has no water on it to begin with.
#pragma omp parallel for
  for (unsigned int i = 0; i < label.size(); i++) {
    if (topo.is_no_data(i) || label(i) == dh::OCEAN) {
      label(i) = dh::OCEAN;
      wtd(i)   = 0;
    }
  }

  rd::Timer timer_calc;
  timer_calc.start();

  // Generate flow directions, label all the depressions, and get the hierarchy
  // connecting them
  std::cout << "p Getting depression hierarchy..." << std::endl;

#ifdef RICHDEM_USE_BOOST_SERIALIZATION
  dh::DepressionHierarchy<double> deps;
  if (!save_dh_filename.empty()) {
    if (std::filesystem::exists(save_dh_filename)) {
      // Save DH
      std::ifstream ifs(save_dh_filename);
      boost::archive::binary_iarchive ia(ifs);
      ia >> deps >> flowdirs >> label;
      std::cout << "m Loading DH from " << save_dh_filename << std::endl;
    } else {
      // Load DH
      deps = dh::get_depression_hierarchy<double, rd::Topology::D8>(topo, label, flowdirs);
      std::ofstream ofs(save_dh_filename);
      boost::archive::binary_oarchive oa(ofs);
      oa << deps << flowdirs << label;
      std::cout << "m Saving DH to " << save_dh_filename << std::endl;
    }
  } else {
    deps = dh::get_depression_hierarchy<double, rd::Topology::D8>(topo, label, flowdirs);
  }
#else
  auto deps = dh::get_depression_hierarchy<double, rd::Topology::D8>(topo, label, flowdirs);
#endif

  std::cout << "p Performing fill_spill_merge..." << std::endl;
  dh::fill_spill_merge(topo, label, flowdirs, deps, wtd);

  timer_calc.stop();

  timer_io.start();

  // Output the water table depth
  rd::write_raster(output_prefix + "-wtd.tif", wtd, raster.meta, analysis);

  for (unsigned int i = 0; i < topo.size(); i++) {
    if (!topo.is_no_data(i)) {
      wtd(i) += topo(i);
    }
  }

  // Output the new height of the hydraulic surface
  rd::write_raster(output_prefix + "-hydrologic-surface-height.tif", wtd, raster.meta, analysis);

  timer_io.stop();

  std::cout << "Finished." << std::endl;
  std::cout << "IO time   = " << timer_io.accumulated() << " s" << std::endl;
  std::cout << "Calc time = " << timer_calc.accumulated() << " s" << std::endl;

  return 0;
}
