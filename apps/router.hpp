#pragma once

#include <richdem/common/Array2D.hpp>
#include <richdem/common/gdal.hpp>
#include <richdem/io/raster.hpp>

#include <iostream>
#include <string>
#include <utility>

// Reads a raster using the native type of its cells and then passes it, following
// any other arguments, to the overload of PerformAlgorithm() which accepts it.
template <typename... Args>
int PerformAlgorithm(std::string inputfile, Args... args) {
  switch (richdem::peekGDALType(inputfile)) {
    case GDT_Byte:
      return PerformAlgorithm(args..., richdem::ReadRaster<uint8_t>(inputfile));
    case GDT_UInt16:
      return PerformAlgorithm(args..., richdem::ReadRaster<uint16_t>(inputfile));
    case GDT_Int16:
      return PerformAlgorithm(args..., richdem::ReadRaster<int16_t>(inputfile));
    case GDT_UInt32:
      return PerformAlgorithm(args..., richdem::ReadRaster<uint32_t>(inputfile));
    case GDT_Int32:
      return PerformAlgorithm(args..., richdem::ReadRaster<int32_t>(inputfile));
    case GDT_Float32:
      return PerformAlgorithm(args..., richdem::ReadRaster<float>(inputfile));
    case GDT_Float64:
      return PerformAlgorithm(args..., richdem::ReadRaster<double>(inputfile));
    case GDT_CInt16:
    case GDT_CInt32:
    case GDT_CFloat32:
    case GDT_CFloat64:
      std::cerr << "Complex types are unsupported. Sorry!" << std::endl;
      return -1;
    case GDT_Unknown:
    default:
      std::cerr << "Unrecognised data type: " << GDALGetDataTypeName(richdem::peekGDALType(inputfile)) << std::endl;
      return -1;
  }
}
