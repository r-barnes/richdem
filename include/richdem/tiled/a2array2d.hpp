/**
  @file
  @brief Experimental tile manager for large datasets (TODO)
  @author Richard Barnes
*/
#pragma once

#include <richdem/common/logger.hpp>
#include <richdem/common/layoutfile.hpp>
#include <richdem/tiled/tile_raster.hpp>
#include <richdem/common/gdal.hpp>
#include <richdem/tiled/lru.hpp>
#include "gdal_priv.h"

namespace richdem {

inline GDALDataType peek_layout_type(const std::string &layout_filename) {
  LayoutfileReader lf(layout_filename);

  while(lf.next()){
    if(lf.get_filename().size()==0){
      continue;
    }

    GDALAllRegister();
    std::string tile_path = lf.get_path()+lf.get_filename();
    GDALDataset *fin = (GDALDataset*)GDALOpen(tile_path.c_str(), GA_ReadOnly);
    if(fin==NULL){
      throw std::runtime_error("Could not open '"+(lf.get_path()+lf.get_filename())+"' to determine layout type.");
    }

    GDALRasterBand *band   = fin->GetRasterBand(1);
    GDALDataType data_type = band->GetRasterDataType();

    GDALClose(fin);

    return data_type;
  }

  throw std::runtime_error("Empty layout file!");
}

inline int peek_layout_tile_size(const std::string &layout_filename) {
  LayoutfileReader lf(layout_filename);

  GDALAllRegister();
  while(lf.next()){
    if(lf.get_filename().size()==0){
      continue;
    }

    int height;
    int width;
    GDALDataType dtype;
    get_gdal_dimensions(lf.get_path()+lf.get_filename(),height,width,dtype,NULL);
    return width*height;
  }

  throw std::runtime_error("Empty layout file!");
}

template<class T>
class A2Array2D {
 public:
  bool flipH = false;
  bool flipV = false;
 private:
  template<typename U> friend class A2Array2D;

  std::vector<bool> null_tile_quick;
  int quick_width_in_tiles;
  int quick_height_in_tiles;

  class WrappedArray2D : public TileRaster<T> {
   public:
    using TileRaster<T>::TileRaster;
    bool null_tile         = false;
    bool loaded            = false;
    bool created           = true;
    bool do_set_all        = false; //If true, then set all to 'set_all_val' when tile is loaded
    int create_with_width  = -1;
    int create_with_height = -1;
    T set_all_val          = 0;
    void lazy_set_all(){
      if(do_set_all){
        do_set_all = false;
        Array2D<T>::set_all(set_all_val);
      }
    }
  };
  std::vector< std::vector< WrappedArray2D > > data;

  LRU< WrappedArray2D* > lru;

  int32_t not_null_count          = 0;
  int64_t total_width_in_cells    = 0;
  int64_t total_height_in_cells   = 0;
  int32_t per_tile_width          = 0;
  int32_t per_tile_height         = 0;
  int32_t evictions               = 0;
  int64_t cells_in_not_null_tiles = 0;
  T       no_data_to_set; //Used to disguise null tiles

  bool readonly = true;

  void _load_tile(int tile_x, int tile_y){
    if(is_null_tile(tile_x,tile_y)){
      return;
    }

    auto& tile = data[tile_y][tile_x];

    if(tile.loaded){
      lru.insert(&data[tile_y][tile_x]);
      tile.lazy_set_all();
      return;
    }

    if(lru.full()){
      auto tile_to_unload = lru.back();

      if(readonly){
        tile_to_unload->clear();
      } else {
        tile_to_unload->dump_data();
      }

      evictions++;

      tile_to_unload->loaded = false;
      lru.pop_back();
    }

    if(tile.created){
      tile.load_data();
      tile.print_stamp(5,"Tile load, before reorientating"); //Print stamp before reorientating since this must match parallel_pf.exe
      if(readonly){
        if((tile.geotransform[1]<0) ^ flipH){
          tile.flip_horz();
        }
        if((tile.geotransform[5]>0) ^ flipV){
          tile.flip_vert();
        }
      }
      tile.print_stamp(5,"Tile load, after reorientating"); //Print stamp before reorientating since this must match parallel_pf.exe
    } else {
      if(tile.create_with_width!=-1 && tile.create_with_height!=-1){
        tile.resize(tile.create_with_width,tile.create_with_height);
      } else {
        tile.resize(per_tile_width,per_tile_height);
      }
      tile.created = true;
    }
    tile.loaded = true;
    lru.insert(&data[tile_y][tile_x]);

    tile.lazy_set_all();
  }

 public:

  A2Array2D(std::string layoutfile, int cachesize){
    lru.set_capacity(cachesize);
    readonly = true;

    LayoutfileReader lf(layoutfile);
    while(lf.next()){
      if(lf.new_row()){ //Add a row to the grid of chunks
        data.emplace_back();
      }

      if(lf.is_null_tile()){
        data.back().emplace_back();
        data.back().back().null_tile = true;
        continue;
      }

      not_null_count++;

      data.back().emplace_back(
        lf.get_path()+lf.get_filename(),
        false,
        0,
        0,
        0,
        0,
        false,
        false
      );

      auto &this_tile = data.back().back();

      per_tile_height = std::max(per_tile_height,this_tile.height());
      per_tile_width  = std::max(per_tile_width, this_tile.width() );

      cells_in_not_null_tiles += per_tile_width*per_tile_height;

      this_tile.basename = lf.get_basename();
    }

    quick_width_in_tiles  = width_in_tiles();
    quick_height_in_tiles = height_in_tiles();
    null_tile_quick.resize(quick_width_in_tiles*quick_height_in_tiles, false);

    bool good=true;
    for(int32_t ty=0;ty<height_in_tiles();ty++)
    for(int32_t tx=0;tx<width_in_tiles();tx++){
      null_tile_quick[ty*quick_width_in_tiles+tx] = data[ty][tx].null_tile;
      if(data[ty][tx].null_tile){
        continue;
      }
      if(data[ty][tx].width()!=per_tile_width){
        RDLOG_WARN<<data[ty][tx].filename<<" has a non-standard width. Found "<<data[ty][tx].width()<<" expected "<<per_tile_width<<".";
        good = false;
      }
      if(data[ty][tx].height()!=per_tile_height){
        RDLOG_WARN<<data[ty][tx].filename<<" has a non-standard height. Found "<<data[ty][tx].height()<<" expected "<<per_tile_height<<".";
        good = false;
      }
    }

    total_width_in_cells  = width_in_tiles()*std_tile_width();
    total_height_in_cells = height_in_tiles()*std_tile_height();

    if(!good){
      throw std::runtime_error("Not all tiles had the same dimensions!");
    }

    RDLOG_MISC<<"Total width = " <<total_width_in_cells;
    RDLOG_MISC<<"Total height = "<<total_height_in_cells;

    RDLOG_MISC<<"Tiles that were not null = "<<not_null_count;
    RDLOG_MISC<<"Total tiles = "<<(data[0].size()*data.size());
  }

  A2Array2D(std::string prefix, int per_tile_width, int per_tile_height, int width, int height, int cachesize){
    lru.set_capacity(cachesize);

    readonly = false;

    this->per_tile_width  = per_tile_width;
    this->per_tile_height = per_tile_height;

    this->total_width_in_cells  = per_tile_width*width;
    this->total_height_in_cells = per_tile_height*height;

    int tile=0;
    for(int y=0;y<height;y++){
      data.emplace_back();
      for(int x=0;x<width;x++){
        tile++;
        data.back().emplace_back();
        data.back().back().set_cache_filename(prefix+std::to_string(tile)+".native");
        data.back().back().created  = false;
      }
    }
  }

  template<class U>
  A2Array2D(std::string filename_template, const A2Array2D<U> &other, int cachesize) {
    lru.set_capacity(cachesize);

    readonly = false;

    per_tile_width        = 0;
    per_tile_height       = 0;
    total_width_in_cells  = other.total_width_in_cells;
    total_height_in_cells = other.total_height_in_cells;
    flipV                 = other.flipV;
    flipH                 = other.flipH;

    quick_width_in_tiles  = other.quick_width_in_tiles;
    quick_height_in_tiles = other.quick_height_in_tiles;
    null_tile_quick       = other.null_tile_quick;

    for(int32_t y=0;y<other.height_in_tiles();y++){
      data.emplace_back();
      for(int32_t x=0;x<other.width_in_tiles();x++){
        data.back().emplace_back();
        auto &this_tile  = data.back().back();
        auto &other_tile = other.data[y][x];

        this_tile.template_copy(other_tile);
        this_tile.filename = filename_template;
        this_tile.filename.replace(data[y][x].filename.find("%f"), 2, data[y][x].basename);
        per_tile_width               = std::max(per_tile_width, other_tile.width() );
        per_tile_height              = std::max(per_tile_height,other_tile.height());
        this_tile.create_with_width  = other_tile.width();
        this_tile.create_with_height = other_tile.height();
        this_tile.null_tile          = other_tile.null_tile;
        this_tile.created            = false;
      }
    }
  }

  // T& getn(int tx, int ty, int x, int y, int dx, int dy){
  //   x += dx;
  //   y += dy;
  //   if(x<0){
  //     tx--;
  //     x = per_tile_width-1;
  //   } else if (x==per_tile_width) {
  //     tx++;
  //     x=0;
  //   }
  //   if(y<0){
  //     ty--;
  //     y = per_tile_height-1;
  //   } else if (y==per_tile_height){
  //     ty++;
  //     y=0;
  //   }
  //   assert(x>=0);
  //   assert(y>=0);
  //   assert(x<per_tile_width);
  //   assert(y<per_tile_height);
  //   assert(tx>=0);
  //   assert(ty>=0);
  //   assert(tx<width_in_tiles());
  //   assert(ty<height_in_tiles());
  //   return data[ty][tx](x,y);
  // }

  // T& operator()(int tx, int ty, int x, int y){
  //   assert(x>=0);
  //   assert(y>=0);
  //   assert(x<per_tile_width);
  //   assert(y<per_tile_height);
  //   assert(tx>=0);
  //   assert(ty>=0);
  //   assert(tx<width_in_tiles());
  //   assert(ty<height_in_tiles());
  //   _load_tile(tx, ty);
  //   return data[ty][tx](x,y);
  // }

  T& operator()(int32_t tx, int32_t ty, int32_t x, int32_t y){
    assert(tx>=0);
    assert(ty>=0);
    assert(tx<width_in_tiles());
    assert(ty<height_in_tiles());
    assert(width_in_tiles()>0);
    assert(height_in_tiles()>0);

    if(is_null_tile(tx,ty)){
      no_data_to_set = data[ty][tx].no_data();
      return no_data_to_set;
    }

    _load_tile(tx, ty);

    assert(x>=0);
    assert(y>=0);
    assert(x<data[ty][tx].width() );
    assert(y<data[ty][tx].height());

    return data[ty][tx](x,y);
  }

  T& operator()(int32_t x, int32_t y){
    assert(x>=0);
    assert(y>=0);
    assert(x<total_width_in_cells);
    assert(y<total_height_in_cells);

    int32_t tile_x = x/per_tile_width;
    int32_t tile_y = y/per_tile_height;
    x              = x%per_tile_width;
    y              = y%per_tile_height;

    if(is_null_tile(tile_x,tile_y)){
      no_data_to_set = data[tile_y][tile_x].no_data();
      return no_data_to_set;
    }

    _load_tile(tile_x, tile_y);

    return data[tile_y][tile_x](x,y);
  }

  void make_quad_index(int32_t x, int32_t y, int32_t &tx, int32_t &ty, int32_t &px, int32_t &py) const {
    assert(x>=0);
    assert(y>=0);
    assert(x<total_width_in_cells);
    assert(y<total_height_in_cells);

    tx = x/per_tile_width;
    px = x%per_tile_width;

    ty = y/per_tile_height;
    py = y%per_tile_height;
  }

  int32_t width() const {
    return total_width_in_cells;
  }

  int32_t height() const {
    return total_height_in_cells;
  }

  int32_t width_in_tiles() const {
    return data.back().size();
  }

  int32_t height_in_tiles() const {
    return data.size();
  }

  int32_t not_null_tiles() const {
    return not_null_count;
  }

  int32_t tile_width(int32_t tx, int32_t ty) const {
    assert(tx>=0);
    assert(ty>=0);
    assert(tx<(int32_t)data[0].size());
    assert(ty<(int32_t)data.size());
    return data[ty][tx].width();
  }

  int32_t tile_height(int32_t tx, int32_t ty) const {
    assert(tx>=0);
    assert(ty>=0);
    assert(tx<width_in_tiles());
    assert(ty<height_in_tiles());
    return data[ty][tx].height();
  }

  int32_t std_tile_height() const {
    return per_tile_height;
  }

  int32_t std_tile_width() const {
    return per_tile_width;
  }

  void set_all(const T &val){
    for(auto &row: data)
    for(auto &tile: row){
      tile.do_set_all  = true;
      tile.set_all_val = val;
    }
  }

  bool is_no_data(int32_t x, int32_t y){
    assert(x>=0);
    assert(y>=0);
    assert(x<total_width_in_cells);
    assert(y<total_height_in_cells);

    int32_t tile_x = x/per_tile_width;
    int32_t tile_y = y/per_tile_height;
    x              = x%per_tile_width;
    y              = y%per_tile_height;

    if(is_null_tile(tile_x,tile_y)){
      return true;
    }

    _load_tile(tile_x, tile_y);

    return data[tile_y][tile_x].is_no_data(x,y);
  }

  bool is_no_data(int32_t tx, int32_t ty, int32_t px, int32_t py){
    assert(tx>=0);
    assert(ty>=0);
    assert(tx<(int32_t)data[0].size());
    assert(ty<(int32_t)data.size());

    assert(px>=0);
    assert(py>=0);
    assert(px<data[ty][tx].width() );
    assert(py<data[ty][tx].height());

    if(is_null_tile(tx,ty)){
      return true;
    }

    _load_tile(tx, ty);

    return data[ty][tx].is_no_data(px,py);
  }

  bool is_readonly() const {
    return readonly;
  }

  ///Returns the GDAL data type of the A2Array2D template type
  GDALDataType my_gdal_type() const {
    return native_type_to_gdal<T>();
  }

  //TODO: Use of checkval here is kinda gross. Is there a good way to get rid of
  //it?
  void save_gdal(std::string outputname_template) {
    int zero_count      = 0;

    auto new_layout_name = outputname_template;
    new_layout_name.replace(new_layout_name.find("%f"),2,"layout");

    LayoutfileWriter lfout(new_layout_name);

    for(int32_t ty=0;ty<height_in_tiles();ty++){
      lfout.add_row();
      for(int32_t tx=0;tx<width_in_tiles();tx++){
        auto& tile = data[ty][tx];

        if(tile.null_tile){
          lfout.add_entry("");
          continue;
        }

        _load_tile(tx,ty);

        tile.print_stamp(5,"Saving, before reorientation");

        if((tile.geotransform[1]<0) ^ flipH){
          tile.flip_horz();
        }
        if((tile.geotransform[5]>0) ^ flipV){
          tile.flip_vert();
        }

        tile.print_stamp(5,"Saving, after reorientation");

        zero_count += tile.countval(NO_FLOW);

        auto temp = outputname_template;
        temp.replace(temp.find("%f"),2,tile.basename);
        lfout.add_entry(temp);

        tile.save_gdal(temp, 0, 0);
      }
    }

    RDLOG_MISC<<"Cells with no flow = "<<zero_count;
  }

  void save_unified_gdal(const std::string outputname){
    GDALDriver *poDriver = GetGDALDriverManager()->GetDriverByName("GTiff");
    if(poDriver==NULL){
      throw std::runtime_error("Could not open GDAL driver!");
    }
    GDALDataset *fout    = poDriver->Create(outputname.c_str(), width(), height(), 1, my_gdal_type(), NULL);
    if(fout==NULL){
      throw std::runtime_error("Could not open file '"+outputname+"' for GDAL save!");
    }

    auto no_data = data[0][0].no_data();
    for(int32_t ty=0;ty<height_in_tiles();ty++)
    for(int32_t tx=0;tx<width_in_tiles();tx++)
      if(data[ty][tx].no_data()!=no_data){
        throw std::runtime_error("Files had differing NoData values :-(");
      }

    auto out_geotransform = data[0][0].geotransform;

    if(out_geotransform.size()!=6){
      throw std::runtime_error("Geotransform of output is not the right size. Found "+std::to_string(out_geotransform.size())+" expected 6.");
    }

    fout->SetGeoTransform(out_geotransform.data());
    fout->SetProjection(data[0][0].projection.c_str());

    GDALRasterBand *oband = fout->GetRasterBand(1);
    oband->SetNoDataValue(no_data);
    oband->Fill(no_data);

    for(int32_t ty=0;ty<height_in_tiles();ty++)
    for(int32_t tx=0;tx<width_in_tiles();tx++){
      auto& tile = data[ty][tx];

      if(tile.null_tile){
        continue;
      }

      _load_tile(tx,ty);

      auto temp = oband->RasterIO(GF_Write, tx*std_tile_width(), ty*std_tile_height(), tile_width(tx,ty), tile_height(tx,ty), data[ty][tx].data(), tile_width(tx,ty), tile_height(tx,ty), my_gdal_type(), 0, 0);
      if(temp!=CE_None){
        throw std::runtime_error("Error writing file!");
      }
    }

    GDALClose(fout);
  }

  void set_no_data(const T &ndval){
    for(auto &row: data)
    for(auto &tile: row)
      if(!tile.null_tile){
        tile.set_no_data(ndval);
      }
  }

  int32_t get_evictions() const {
    return evictions;
  }

  inline bool is_null_tile(int32_t tx, int32_t ty) const {
    return null_tile_quick[ty*quick_width_in_tiles+tx];
  }

  bool is_edge_cell(int32_t x, int32_t y) const {
    return x==0 || y==0 || x==total_width_in_cells-1 || y==total_height_in_cells-1;
  }

  bool in_grid(int32_t x, int32_t y) const {
    return (x>=0 && y>=0 && x<total_width_in_cells && y<total_height_in_cells);
  }

  bool is_interior_cell(int32_t x, int32_t y) const {
    return (1<=x && 1<=y && x<total_width_in_cells-1 && y<total_height_in_cells-1);
  }

  void print_stamp(int size){
    for(int32_t ty=0;ty<height_in_tiles();ty++)
    for(int32_t tx=0;tx<width_in_tiles();tx++){
      if(is_null_tile(tx,ty)){
        continue;
      }

      _load_tile(tx, ty);

      data[ty][tx].print_stamp(size);
    }
  }

  void load_tile(int tx, int ty){
    _load_tile(tx,ty);
  }
};

}
