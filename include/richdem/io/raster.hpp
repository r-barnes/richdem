/**
  @file
  @brief Read and write georeferenced rasters using GDAL

  RichDEM's algorithms operate on bare grids of numbers. Everything which ties
  such a grid to the real world (its geotransform, projection, and metadata
  tags) is held separately in a RasterMetadata object. Tools read a grid along
  with its metadata, run an algorithm on the grid, and then write the result
  using the metadata of the input:

      const auto dem = read_raster<float>("dem.tif");
      Array2D<float> slope;
      ta_slope_riserun(dem.grid, slope, dem.meta.cell_size());
      write_raster("slope.tif", slope, dem.meta, "rd_slope dem.tif slope.tif");
*/
#pragma once

#ifdef USEGDAL

#include <richdem/common/array2d.hpp>
#include <richdem/common/constants.hpp>
#include <richdem/common/gdal.hpp>

#include <gdal_priv.h>

#include <array>
#include <limits>
#include <map>
#include <memory>
#include <optional>
#include <stdexcept>
#include <string>
#include <type_traits>

namespace richdem {

///Metadata tag in which the commands used to produce a raster are recorded
inline constexpr const char *PROCESSING_HISTORY_TAG = "PROCESSING_HISTORY";

///Everything about a raster which isn't the values of its cells
struct RasterMetadata {
  ///Affine transform from cell coordinates to projected coordinates, in GDAL
  ///order. Absent if the raster isn't georeferenced.
  std::optional<std::array<double, 6>> geotransform;
  std::string projection;                  ///< Projection as WKT, or empty
  std::map<std::string, std::string> tags; ///< Tags of the default GDAL domain

  ///Dimensions of the raster's cells in projected units, or 1x1 if the raster
  ///isn't georeferenced
  CellSize cell_size() const;
};

///A grid along with its metadata
template<class T>
struct Raster {
  Array2D<T>     grid; ///< Values of the cells, along with their NoData value
  RasterMetadata meta; ///< Everything else
};

///The dimensions, type, and metadata of a raster file
struct RasterFileInfo {
  int64_t        width  = 0;           ///< Number of cells in each row
  int64_t        height = 0;           ///< Number of rows
  GDALDataType   dtype  = GDT_Unknown; ///< Type of the cells
  std::optional<double> no_data;       ///< Value of NoData cells, if there is one
  RasterMetadata meta;                 ///< Everything else
};

///Part of a raster
struct RasterWindow {
  int64_t x      = 0; ///< First column
  int64_t y      = 0; ///< First row
  int64_t width  = 0; ///< Number of columns
  int64_t height = 0; ///< Number of rows
};

///Closes a GDALDataset when its owner goes out of scope
struct GDALDatasetCloser {
  ///Closes the dataset
  void operator()(GDALDataset *ds) const { GDALClose(ds); }
};

///A GDALDataset which closes itself
using GDALDatasetPtr = std::unique_ptr<GDALDataset, GDALDatasetCloser>;

///Open a raster for reading. Throws if it can't be opened. Thread-safe.
GDALDatasetPtr open_raster(const std::string &filename);

///Get everything about a raster except for its cells
RasterFileInfo read_raster_info(const std::string &filename);

///Create a one-band GeoTIFF. The current time, version of RichDEM, and
///\p command are appended to the raster's processing history. Throws if the dimensions
///aren't positive or are too large for GDAL.
GDALDatasetPtr create_raster(
  const std::string &filename,
  int64_t width,
  int64_t height,
  GDALDataType dtype,
  const RasterMetadata &meta,
  const std::string &command
);

///Flush and close a raster which has been written to. Throws on failure.
void finish_raster(GDALDatasetPtr ds, const std::string &filename);

///Convert a NoData value to the type of the cells it's compared with. Returns nothing if
///no cell of that type could hold the value.
template<class T>
std::optional<T> to_no_data(const double val){
  using limits = std::numeric_limits<T>;
  if constexpr(std::is_floating_point_v<T>){
    //Some files store the decimal representation of the most extreme float, which may be
    //ever so slightly out of range
    if(!std::isfinite(val) || std::abs(val)<=limits::max()){
      return static_cast<T>(val);
    } else if(std::abs(val)<=1.000001*limits::max()){
      return std::copysign(limits::max(), static_cast<T>(val<0 ? -1 : 1));
    }
  } else {
    //The greatest 64-bit integers aren't representable as doubles, so compare with the
    //next power of two instead
    if(val>=static_cast<double>(limits::lowest()) && val<std::ldexp(1., limits::digits) && val==std::floor(val)){
      return static_cast<T>(val);
    }
  }
  return std::nullopt;
}

///Read the first band of a raster, converting its cells to type \p T. If a window is
///given, only that part is read and the geotransform is that of the part.
template<class T>
Raster<T> read_raster(const std::string &filename, const std::optional<RasterWindow> &window = std::nullopt){
  const auto info = read_raster_info(filename);
  const auto ds   = open_raster(filename);

  Raster<T> ret;
  ret.meta = info.meta;

  const auto w = window.value_or(RasterWindow{0, 0, info.width, info.height});
  if(w.x<0 || w.y<0 || w.width<1 || w.height<1 || w.width>info.width-w.x || w.height>info.height-w.y){
    throw std::invalid_argument("The window isn't within '"+filename+"'!");
  }
  if(ret.meta.geotransform){
    auto &gt = *ret.meta.geotransform;
    gt[0] += w.x*gt[1] + w.y*gt[2];
    gt[3] += w.x*gt[4] + w.y*gt[5];
  }

  ret.grid.resize(w.width, w.height);

  //A NoData value which T can't represent can't appear among the cells
  ret.grid.clear_no_data();
  if(info.no_data){
    if(const auto no_data = to_no_data<T>(*info.no_data)){
      ret.grid.set_no_data(*no_data);
    }
  }

  const auto err = ds->GetRasterBand(1)->RasterIO(
    GF_Read, w.x, w.y, w.width, w.height,
    ret.grid.data(), w.width, w.height, native_type_to_gdal<T>(), 0, 0
  );
  if(err!=CE_None){
    throw std::runtime_error("Could not read the cells of '"+filename+"'!");
  }

  return ret;
}

/**
  @brief Write a grid to a GeoTIFF

  @param[in] filename  File to create
  @param[in] grid      Cells to write. The grid's NoData value is written too.
  @param[in] meta      Metadata to attach, usually that of the tool's input
  @param[in] command   Command used to generate the grid. Appended to the
                       processing history.
*/
template<class T>
void write_raster(
  const std::string &filename,
  const Array2D<T> &grid,
  const RasterMetadata &meta,
  const std::string &command
){
  auto ds    = create_raster(filename, grid.width(), grid.height(), native_type_to_gdal<T>(), meta, command);
  auto *band = ds->GetRasterBand(1);

  if(grid.has_no_data()){
    band->SetNoDataValue(static_cast<double>(grid.no_data()));
  }

  const auto err = band->RasterIO(
    GF_Write, 0, 0, grid.width(), grid.height(),
    const_cast<T*>(grid.data()), grid.width(), grid.height(), native_type_to_gdal<T>(), 0, 0
  );
  if(err!=CE_None){
    throw std::runtime_error("Could not write the cells of '"+filename+"'!");
  }

  finish_raster(std::move(ds), filename);
}

}

#endif
