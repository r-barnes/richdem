#pragma once

#include <richdem/common/array2d.hpp>
#include <richdem/io/raster.hpp>

#include <exception>
#include <iostream>
#include <limits>
#include <string>
#include <utility>

#include "views.hpp"

// Reads the outputs of rd_flow_accumulation.exe and rd_terrain_attribute.exe, combines
// them using `calculate(accumulation, slope, out, cell)`, and writes the result.
// Errors are displayed and cause the program to report failure.
template <class F>
int write_flow_index(
    const std::string& accum_name,
    const std::string& slope_name,
    const std::string& output,
    const std::string& analysis,
    const F calculate) try {
  auto accum      = richdem::read_raster<double>(accum_name);
  auto slope      = richdem::read_raster<float>(slope_name).grid;
  const auto cell = accum.meta.cell_size();

  // Mark NoData as the interface expects
  if (accum.grid.has_no_data()) {
    accum.grid.replace(accum.grid.no_data(), richdem::ACCUM_NO_DATA);
  }
  if (slope.has_no_data()) {
    slope.replace(slope.no_data(), std::numeric_limits<float>::quiet_NaN());
  }

  richdem::Array2D<float> result(accum.grid.width(), accum.grid.height());
  result.set_no_data(std::numeric_limits<float>::quiet_NaN());
  calculate(view(std::as_const(accum.grid)), view(std::as_const(slope)), view(result), cell);

  richdem::write_raster(output, result, accum.meta, analysis);

  return 0;
} catch (const std::exception& e) {
  std::cerr << "Error: " << e.what() << std::endl;
  return -1;
}
