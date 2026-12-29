/**
  @file
  @brief A raster tile which can be moved between RAM and disk

  The tiled algorithms work on datasets which are too large to hold in RAM. They
  need rasters which represent part of a larger file and which can be evicted to
  disk and later reloaded. This is kept apart from Array2D because no other part
  of RichDEM needs it. New code should use `richdem/io/raster.hpp`.
*/
#pragma once

#include <richdem/common/array2d.hpp>
#include <richdem/common/gdal.hpp>
#include <richdem/common/logger.hpp>
#include <richdem/common/version.hpp>

//These enable compression in the load_native() and save_to_cache() methods
#ifdef WITH_COMPRESSION
#include <boost/iostreams/filtering_stream.hpp>
#include <boost/iostreams/filter/zlib.hpp>
#endif

#include <ctime>
#include <fstream>
#include <map>
#include <stdexcept>
#include <string>
#include <vector>

namespace richdem {

///An Array2D along with its georeferencing and its location on disk
template<class T>
class TileRaster : public Array2D<T> {
 public:
  using typename Array2D<T>::xy_t;
  using typename Array2D<T>::i_t;
  using Array2D<T>::width;
  using Array2D<T>::height;
  using Array2D<T>::size;
  using Array2D<T>::empty;
  using Array2D<T>::resize;
  using Array2D<T>::clear;

  std::string filename;                        ///< File, if any, from which the data was loaded
  std::string basename;                        ///< Filename without path or extension
  std::vector<double> geotransform;            ///< Geotransform of the whole raster
  std::string projection;                      ///< Projection of the raster
  std::map<std::string, std::string> metadata; ///< Raster's metadata tags

 private:
  using Array2D<T>::_data;
  using Array2D<T>::no_data_value;
  using Array2D<T>::view_width;
  using Array2D<T>::view_height;

  ///@{ Location of this tile within the raster it was loaded from
  xy_t view_xoff = 0;
  xy_t view_yoff = 0;
  ///@}

  ///If TRUE, load_data() loads data from the cache, assuming the native format.
  ///Otherwise, it assumes it is loading from a GDAL file.
  bool from_cache = false;

  #ifdef USEGDAL
  static GDALDataType my_gdal_type() { return native_type_to_gdal<T>(); }

  static std::map<std::string, std::string> read_tags(GDALDataset *ds){
    std::map<std::string, std::string> ret;
    char **tags = ds->GetMetadata();
    for(int i=0;tags!=nullptr && tags[i]!=nullptr;i++){
      const std::string tag = tags[i];
      const auto equals     = tag.find('=');
      if(equals!=std::string::npos){
        ret[tag.substr(0,equals)] = tag.substr(equals+1);
      }
    }
    return ret;
  }

  ///Loads a rectangular portion of a GDAL raster
  void load_gdal(const std::string &input_filename, xy_t xOffset=0, xy_t yOffset=0, xy_t part_width=0, xy_t part_height=0, bool exact=false, bool read_cells=true){
    assert(empty());

    from_cache = false;

    this->filename = input_filename;

    RDLOG_PROGRESS<<"Trying to open file '"<<filename<<"'...";

    GDALDataset *fin = (GDALDataset*)GDALOpen(filename.c_str(), GA_ReadOnly);
    if(fin==NULL){
      throw std::runtime_error("Could not open file '"+filename+"' with GDAL!");
    }

    geotransform.resize(6);
    if(fin->GetGeoTransform(geotransform.data())!=CE_None){
      RDLOG_WARN<<"Could not get a geotransform from '"<<filename<<"'! Setting to an arbitrary standard geotransform.";
      geotransform = {{1000., 1., 0., 1000., 0., -1.}};
    }

    metadata = read_tags(fin);

    const char* projection_string=fin->GetProjectionRef();
    projection = std::string(projection_string);

    GDALRasterBand *band = fin->GetRasterBand(1);

    xy_t total_width  = band->GetXSize();         //Returns an int
    xy_t total_height = band->GetYSize();         //Returns an int
    this->set_no_data(band->GetNoDataValue());

    if(exact && (total_width-xOffset!=part_width || total_height-yOffset!=part_height)){
      throw std::runtime_error("Tile dimensions did not match expectations!");
    }

    //TODO: What's going on here?

    if(xOffset+part_width>=total_width){
      part_width  = total_width-xOffset;
    }
    if(yOffset+part_height>=total_height){
      part_height = total_height-yOffset;
    }

    if(part_width==0){
      part_width = total_width;
    }
    view_width = part_width;

    if(part_height==0){
      part_height = total_height;
    }
    view_height = part_height;

    view_xoff = xOffset;
    view_yoff = yOffset;

    GDALClose(fin);

    if(read_cells){
      load_data();
    }
  }
  #endif

  ///Loads a file written by save_to_cache()
  void load_native(const std::string &input_filename, bool read_cells=true){
    std::ifstream fin(input_filename, std::ios::in | std::ios::binary);

    if(!fin.good()){
      throw std::runtime_error("Failed to load native file '" + input_filename +"!");
    }

    this->filename = input_filename;
    from_cache    = true;

    #ifdef WITH_COMPRESSION
      boost::iostreams::filtering_istream in;
      in.push(boost::iostreams::zlib_decompressor());
      in.push(fin);
    #else
      auto &in = fin;
    #endif

    in.read(reinterpret_cast<char*>(&view_height),    sizeof(xy_t));
    in.read(reinterpret_cast<char*>(&view_width),     sizeof(xy_t));
    in.read(reinterpret_cast<char*>(&view_xoff),      sizeof(xy_t));
    in.read(reinterpret_cast<char*>(&view_yoff),      sizeof(xy_t));
    in.read(reinterpret_cast<char*>(&no_data_value),        sizeof(T  ));
    geotransform.resize(6);
    in.read(reinterpret_cast<char*>(geotransform.data()), 6*sizeof(double));

    std::string::size_type projection_size;
    in.read(reinterpret_cast<char*>(&projection_size), sizeof(std::string::size_type));
    projection.resize(projection_size,' ');
    in.read(reinterpret_cast<char*>(&projection[0]), projection.size()*sizeof(char));

    if(read_cells){
      resize(view_width,view_height);
      in.read(reinterpret_cast<char*>(_data.data()), size()*sizeof(T));
    }
  }

 public:
  TileRaster(){
    #ifdef USEGDAL
    //GDALAllRegister() is not thread-safe, but the initialization of
    //function-local statics is
    static const bool gdal_registered = [](){ GDALAllRegister(); return true; }();
    (void)gdal_registered;
    #endif
  }

  TileRaster(const xy_t width, const xy_t height, const T &val = T()) : TileRaster() {
    resize(width, height, val);
  }

  ///Create a tile with the dimensions and georeferencing of another tile
  template<class U>
  TileRaster(const TileRaster<U> &other, const T &val = T()) : TileRaster() {
    template_copy(other);
    resize(other.width(), other.height(), val);
  }

  /**
    @brief Load a tile, or prepare to load it later

    @param[in] input_filename  File to load
    @param[in] native          Whether the file was written by save_to_cache(). If
                               not, it is loaded with GDAL.
    @param[in] exact           Throw if the tile's far corner isn't the corner of
                               the file
    @param[in] read_cells      If FALSE, only the header is read. The cells can
                               be loaded later with load_data().
  */
  TileRaster(const std::string &input_filename, bool native, xy_t xOffset=0, xy_t yOffset=0, xy_t part_width=0, xy_t part_height=0, bool exact=false, bool read_cells=true) : TileRaster() {
    if(native){
      load_native(input_filename, read_cells);
    } else {
      #ifdef USEGDAL
      load_gdal(input_filename, xOffset, yOffset, part_width, part_height, exact, read_cells);
      #else
        throw std::runtime_error("RichDEM was not compiled with GDAL!");
      #endif
    }
  }

  ///Copy the georeferencing, but not the cells, of another tile
  template<class U>
  void template_copy(const TileRaster<U> &other){
    geotransform = other.geotransform;
    projection   = other.projection;
    basename     = other.basename;
    metadata     = other.metadata;
  }

  /**
    @brief Saves raster to a simply-structure file on disk, possibly using
           compression.

    @post  Using load_data() after running this function will result in data
           being loaded from the cache, rather than the original file (if any).
  */
  void save_to_cache(const std::string &cache_filename){
    std::fstream fout;

    from_cache     = true;
    this->filename = cache_filename;

    fout.open(filename, std::ios_base::binary | std::ios_base::out | std::ios::trunc);
    if(!fout.good()){
      throw std::logic_error("Failed to open cache file '"+filename+"'.");
    }

    #ifdef WITH_COMPRESSION
      boost::iostreams::filtering_ostream out;
      out.push(boost::iostreams::zlib_compressor());
      out.push(fout);
    #else
      auto &out = fout;
    #endif

    out.write(reinterpret_cast<const char*>(&view_height),    sizeof(xy_t));
    out.write(reinterpret_cast<const char*>(&view_width),     sizeof(xy_t));
    out.write(reinterpret_cast<const char*>(&view_xoff),      sizeof(xy_t));
    out.write(reinterpret_cast<const char*>(&view_yoff),      sizeof(xy_t));
    out.write(reinterpret_cast<const char*>(&no_data_value),        sizeof(T  ));

    if(geotransform.empty()){
      geotransform = {{1000., 1., 0., 1000., 0., -1.}};
    }
    out.write(reinterpret_cast<const char*>(geotransform.data()), 6*sizeof(double));
    std::string::size_type projection_size = projection.size();
    out.write(reinterpret_cast<const char*>(&projection_size), sizeof(std::string::size_type));
    out.write(reinterpret_cast<const char*>(projection.data()), projection.size()*sizeof(const char));

    out.write(reinterpret_cast<const char*>(_data.data()), size()*sizeof(T));
  }

  void set_cache_filename(const std::string &input_filename){
    this->filename = input_filename;
  }

  /**
    @brief Caches the raster data and all its properties to disk. Data is then
           purged from RAM.

    @post  Calls to load_data() after this will result in data being loaded from
           the cache.
  */
  void dump_data(){
    save_to_cache(filename);
    clear();
  }

  /**
    @brief Loads data from disk into RAM.

    If dump_data() has been previously called, data is loaded from the cache;
    otherwise, it is loaded from a GDAL file. No data is loaded if data is
    already present in RAM.
  */
  void load_data() {
    if(!_data.empty()){
      throw std::runtime_error("Data already loaded!");
    }

    if(from_cache){
      load_native(filename, true);
    } else {
      #ifdef USEGDAL
      GDALDataset *fin = (GDALDataset*)GDALOpen(filename.c_str(), GA_ReadOnly);
        if(fin==NULL){
          throw std::runtime_error("Failed to load_data() into tile from '"+filename+"'");
        }

      GDALRasterBand *band = fin->GetRasterBand(1);

      resize(view_width,view_height);
      auto temp = band->RasterIO( GF_Read, view_xoff, view_yoff, view_width, view_height, _data.data(), view_width, view_height, my_gdal_type(), 0, 0 );
      if(temp!=CE_None){
        throw std::runtime_error("An error occured while trying to read '"+filename+"' into RAM with GDAL.");
      }

      GDALClose(fin);
      #else
        throw std::runtime_error("RichDEM was not compiled with GDAL!");
      #endif
    }
  }

  #ifdef USEGDAL
  ///Save the tile. The offsets are the position of the tile, in cells, within
  ///the raster described by its geotransform.
  void save_gdal(const std::string &output_filename, const std::string &metadata_str="", xy_t xoffset=0, xy_t yoffset=0, bool compress=false){
    char **papszOptions = NULL;
    if(compress){
      papszOptions = CSLSetNameValue( papszOptions, "COMPRESS", "DEFLATE" );
      papszOptions = CSLSetNameValue( papszOptions, "ZLEVEL",   "6" );
    }

    GDALDriver *poDriver = GetGDALDriverManager()->GetDriverByName("GTiff");
    if(poDriver==NULL){
      throw std::runtime_error("Could not open GDAL driver!");
    }
    GDALDataset *fout    = poDriver->Create(output_filename.c_str(), width(), height(), 1, my_gdal_type(), papszOptions);
    if(fout==NULL){
      throw std::runtime_error("Could not open file '"+output_filename+"' for GDAL save!");
    }

    GDALRasterBand *oband = fout->GetRasterBand(1);
    oband->SetNoDataValue(no_data_value);

    //TIFFTAG_SOFTWARE
    //TIFFTAG_ARTIST
    {
      std::time_t the_time = std::time(nullptr);
      char time_str[64];
      std::strftime(time_str, sizeof(time_str), "%Y-%m-%d %H:%M:%S UTC", std::gmtime(&the_time));
      fout->SetMetadataItem("TIFFTAG_DATETIME",   time_str);
      fout->SetMetadataItem("TIFFTAG_SOFTWARE",   program_identifier.c_str());

      auto &history = metadata["PROCESSING_HISTORY"];
      if(!history.empty()){
        history += "\n";
      }
      history += std::string(time_str) + " | " + program_identifier + " | " + (metadata_str.empty() ? "Unspecified Operation" : metadata_str);
    }

    for(const auto &kv: metadata)
      fout->SetMetadataItem(kv.first.c_str(), kv.second.c_str());

    //The geotransform maps each grid cell to a point in an affine-transformed
    //projection of the actual terrain. The geostransform is specified as follows:
    //    Xgeo = GT(0) + Xpixel*GT(1) + Yline*GT(2)
    //    Ygeo = GT(3) + Xpixel*GT(4) + Yline*GT(5)
    //In case of north up images, the GT(2) and GT(4) coefficients are zero, and
    //the GT(1) is pixel width, and GT(5) is pixel height. The (GT(0),GT(3))
    //position is the top left corner of the top left pixel of the raster.

    if(!geotransform.empty()){
      auto out_geotransform = geotransform;

      if(out_geotransform.size()!=6){
        throw std::runtime_error("Geotransform of output is not the right size. Found "+std::to_string(out_geotransform.size())+" expected 6.");
      }

      //We shift the top-left pixel of hte image eastward to the appropriate
      //coordinate
      out_geotransform[0] += xoffset*geotransform[1];

      //We shift the top-left pixel of the image southward to the appropriate
      //coordinate
      out_geotransform[3] += yoffset*geotransform[5];

      fout->SetGeoTransform(out_geotransform.data());
    }

    if(!projection.empty()){
      fout->SetProjection(projection.c_str());
    }

    auto temp = oband->RasterIO(GF_Write, 0, 0, view_width, view_height, _data.data(), view_width, view_height, my_gdal_type(), 0, 0);
    if(temp!=CE_None){
      throw std::runtime_error("Error writing file with save_gdal()!");
    }

    GDALClose(fout);
  }
  #endif
};

}
