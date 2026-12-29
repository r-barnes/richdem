#pragma once

#include <richdem/common/array2d.hpp>
#include <richdem/common/gdal.hpp>
#include <richdem/io/raster.hpp>

#include <exception>
#include <iostream>
#include <string>
#include <utility>

// Reads a raster using the native type of its cells and then passes it, following
// any other arguments, to the overload of perform_algorithm() which accepts it.
// Errors are displayed and cause the program to report failure.
template <typename... Args>
int perform_algorithm(std::string inputfile, Args... args) try {
  switch (richdem::peek_gdal_type(inputfile)) {
    case GDT_Byte: return perform_algorithm(args..., richdem::read_raster<uint8_t>(inputfile));
    case GDT_UInt16: return perform_algorithm(args..., richdem::read_raster<uint16_t>(inputfile));
    case GDT_Int16: return perform_algorithm(args..., richdem::read_raster<int16_t>(inputfile));
    case GDT_UInt32: return perform_algorithm(args..., richdem::read_raster<uint32_t>(inputfile));
    case GDT_Int32: return perform_algorithm(args..., richdem::read_raster<int32_t>(inputfile));
    case GDT_Float32: return perform_algorithm(args..., richdem::read_raster<float>(inputfile));
    case GDT_Float64: return perform_algorithm(args..., richdem::read_raster<double>(inputfile));
    case GDT_CInt16:
    case GDT_CInt32:
    case GDT_CFloat32:
    case GDT_CFloat64: std::cerr << "Complex types are unsupported. Sorry!" << std::endl; return -1;
    case GDT_Unknown:
    default:
      std::cerr << "Unrecognised data type: " << GDALGetDataTypeName(richdem::peek_gdal_type(inputfile)) << std::endl;
      return -1;
  }
} catch (const std::exception& e) {
  std::cerr << "Error: " << e.what() << std::endl;
  return -1;
}
