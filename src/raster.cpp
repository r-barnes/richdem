#include <richdem/io/raster.hpp>

#ifdef USEGDAL

#include <richdem/common/version.hpp>

#include <cpl_error.h>
#include <cpl_string.h>

#include <cmath>
#include <cstdint>
#include <ctime>
#include <limits>
#include <stdexcept>
#include <string>

namespace richdem {

CellSize RasterMetadata::cell_size() const {
  if(!geotransform){
    return {};
  }
  const auto &gt = *geotransform;
  //The off-diagonal terms are zero unless the raster is rotated
  return {std::hypot(gt[1], gt[4]), std::hypot(gt[2], gt[5])};
}

GDALDatasetPtr open_raster(const std::string &filename){
  //GDALAllRegister() is not thread-safe, but the initialization of
  //function-local statics is
  static const bool registered = [](){ GDALAllRegister(); return true; }();
  (void)registered;

  GDALDatasetPtr ds(static_cast<GDALDataset*>(GDALOpen(filename.c_str(), GA_ReadOnly)));
  if(!ds){
    throw std::runtime_error("Could not open file '"+filename+"' with GDAL!");
  }
  if(ds->GetRasterCount()<1){
    throw std::runtime_error("File '"+filename+"' has no raster bands!");
  }
  return ds;
}

RasterFileInfo read_raster_info(const std::string &filename){
  const auto ds = open_raster(filename);
  auto *band    = ds->GetRasterBand(1);

  RasterFileInfo info;
  info.width  = band->GetXSize();
  info.height = band->GetYSize();
  info.dtype  = band->GetRasterDataType();

  int has_no_data      = 0;
  const double no_data = band->GetNoDataValue(&has_no_data);
  if(has_no_data){
    //Cells are rounded to the precision of the file, so NoData must be too. Otherwise,
    //-9999.9 wouldn't match the cells of a 32-bit file which was read as doubles.
    const auto rounded = to_no_data<float>(no_data);
    info.no_data       = (info.dtype==GDT_Float32 && rounded) ? *rounded : no_data;
  }

  std::array<double, 6> gt;
  if(ds->GetGeoTransform(gt.data())==CE_None){
    info.meta.geotransform = gt;
  }

  info.meta.projection = ds->GetProjectionRef();

  char **tags = ds->GetMetadata();
  for(int i=0;tags!=nullptr && tags[i]!=nullptr;i++){
    const std::string tag = tags[i];
    const auto equals     = tag.find('=');
    if(equals!=std::string::npos){
      info.meta.tags[tag.substr(0,equals)] = tag.substr(equals+1);
    }
  }

  return info;
}

GDALDatasetPtr create_raster(
  const std::string &filename,
  const int64_t width,
  const int64_t height,
  const GDALDataType dtype,
  const RasterMetadata &meta,
  const std::string &command
){
  //GDAL uses ints for dimensions
  constexpr int64_t max_dimension = std::numeric_limits<int>::max();
  if(width<1 || height<1 || width>max_dimension || height>max_dimension){
    throw std::invalid_argument(
      "Could not create file '"+filename+"': its dimensions must be between 1 and "+std::to_string(max_dimension)
      +"! Got "+std::to_string(width)+"x"+std::to_string(height)+"."
    );
  }

  static const bool registered = [](){ GDALAllRegister(); return true; }();
  (void)registered;

  auto *const driver = GetGDALDriverManager()->GetDriverByName("GTiff");
  if(driver==nullptr){
    throw std::runtime_error("GDAL has no GeoTIFF driver!");
  }

  GDALDatasetPtr ds(driver->Create(filename.c_str(), width, height, 1, dtype, nullptr));
  if(!ds){
    throw std::runtime_error("Could not create file '"+filename+"' with GDAL!");
  }

  const std::time_t the_time = std::time(nullptr);
  char time_str[64];
  std::strftime(time_str, sizeof(time_str), "%Y-%m-%d %H:%M:%S UTC", std::gmtime(&the_time));

  auto tags      = meta.tags;
  auto &history  = tags[PROCESSING_HISTORY_TAG];
  if(!history.empty()){
    history += "\n";
  }
  history += std::string(time_str) + " | " + program_identifier + " | " + command;
  tags["TIFFTAG_DATETIME"] = time_str;
  tags["TIFFTAG_SOFTWARE"] = program_identifier;

  for(const auto &[key, value]: tags)
    ds->SetMetadataItem(key.c_str(), value.c_str());

  if(meta.geotransform){
    auto gt = *meta.geotransform;
    ds->SetGeoTransform(gt.data());
  }

  if(!meta.projection.empty() && ds->SetProjection(meta.projection.c_str())!=CE_None){
    throw std::runtime_error("Could not set the projection of '"+filename+"'!");
  }

  return ds;
}

void finish_raster(GDALDatasetPtr ds, const std::string &filename){
  //GDAL reports problems encountered while closing a file, such as a full disk,
  //only through its error state
  CPLErrorReset();
  ds->FlushCache();
  ds.reset();
  if(CPLGetLastErrorType()>=CE_Failure){
    throw std::runtime_error("Could not write '"+filename+"': "+CPLGetLastErrorMsg());
  }
}

}

#endif
