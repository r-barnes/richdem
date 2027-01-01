/**
  @file
  @brief How tiles fit together and how the cells of their perimeters are numbered

  The tiled algorithms describe a tile by the cells of its perimeter, using vectors
  with one element for each cell. Cells are ordered: the top row, the bottom row, the
  rest of the left column, and the rest of the right column.
*/
#pragma once

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <optional>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace richdem::tiled {

///The dimensions of a tile. If the width is zero, there is no tile.
struct TileSize {
  int64_t width  = 0;
  int64_t height = 0;

  TileSize() = default;

  ///Throws if the tile is too large for the types used below
  TileSize(const int64_t width, const int64_t height) : width(width), height(height) { check(); }

  bool empty() const { return width==0; }

  ///Number of cells in the perimeter
  uint32_t perimeter() const {
    if(empty()){
      return 0;
    }
    if(width==1 || height==1){
      return width*height;
    }
    return 2*(width+height)-4;
  }

  bool on_perimeter(const int32_t x, const int32_t y) const {
    return x==0 || y==0 || x==width-1 || y==height-1;
  }

  ///Position in the perimeter of a cell which is on the perimeter
  uint32_t index(const int32_t x, const int32_t y) const {
    if(y==0){
      return x;
    }
    if(y==height-1){
      return width+x;
    }
    if(x==0){
      return 2*width+(y-1);
    }
    return 2*width+(height-2)+(y-1);
  }

  ///Coordinates of a cell of the perimeter. The inverse of index().
  std::pair<int32_t,int32_t> coordinates(const uint32_t index) const {
    const int64_t i = index;
    if(i<width){
      return {i, 0};
    }
    if(i<2*static_cast<int64_t>(width)){
      return {i-width, height-1};
    }
    const int64_t side = i-2*static_cast<int64_t>(width);
    if(side<height-2){
      return {0, side+1};
    }
    return {width-1, side-(height-2)+1};
  }

  ///Call `f(x, y)` for each cell of the perimeter, in order
  template<class F>
  void for_perimeter(const F f) const {
    for(int32_t x=0;x<width;x++)
      f(x, 0);
    if(height>1){
      for(int32_t x=0;x<width;x++)
        f(x, height-1);
    }
    for(int32_t y=1;y<height-1;y++)
      f(0, y);
    if(width>1){
      for(int32_t y=1;y<height-1;y++)
        f(width-1, y);
    }
  }

  ///Mirror a perimeter from left to right (`flip_x`) and/or top to bottom (`flip_y`)
  template<class T>
  std::vector<T> flip(const std::vector<T> &values, const bool flip_x, const bool flip_y) const {
    std::vector<T> ret;
    ret.reserve(values.size());
    for_perimeter([&](const int32_t x, const int32_t y){
      ret.push_back(values.at(index(flip_x ? width-1-x : x, flip_y ? height-1-y : y)));
    });
    return ret;
  }

  template<class Archive>
  void serialize(Archive &ar){
    ar(width, height);
    check();
  }

 private:
  ///Coordinates are 32-bit and signed. Positions in the perimeter are 32-bit and unsigned.
  void check() const {
    constexpr int64_t max_dimension = std::numeric_limits<int32_t>::max();
    constexpr int64_t max_perimeter = std::numeric_limits<uint32_t>::max();
    if(
      width<0 || height<0 || (width>0 && height==0) || width>max_dimension || height>max_dimension
      || (width>1 && height>1 && 2*(width+height)-4>max_perimeter)
    ){
      throw std::invalid_argument("A tile can't have the dimensions "+std::to_string(width)+"x"+std::to_string(height)+"!");
    }
  }
};

///A grid of tiles
class TileLayout {
 public:
  ///A cell of a tile
  struct Cell {
    size_t tile;
    int64_t x;
    int64_t y;
  };

  /**
    @param[in] sizes       Tiles from left to right and then from top to bottom. Tiles
                           in the same row must have the same height. Tiles in the same
                           column must have the same width.
    @param[in] grid_width  Number of tiles in each row
  */
  TileLayout(std::vector<TileSize> sizes, const int grid_width) : sizes(std::move(sizes)), grid_width(grid_width) {
    if(grid_width<=0 || this->sizes.size()%grid_width!=0){
      throw std::invalid_argument("The number of tiles must be a multiple of the number in each row!");
    }

    std::vector<int64_t> widths(grid_width), heights(this->sizes.size()/grid_width);
    for(size_t t=0;t<this->sizes.size();t++){
      if(this->sizes[t].empty()){
        continue;
      }
      auto &width  = widths [t%grid_width];
      auto &height = heights[t/grid_width];
      if(width ==0){
        width  = this->sizes[t].width;
      }
      if(height==0){
        height = this->sizes[t].height;
      }
      if(width!=this->sizes[t].width || height!=this->sizes[t].height){
        throw std::invalid_argument("Tiles in the same row or column must have the same height or width!");
      }
    }
  }

  ///Find the cell of another tile which corresponds to coordinates just outside of
  ///this tile, if there is one
  std::optional<Cell> outside(const size_t tile, const int32_t x, const int32_t y) const {
    const auto &size = sizes[tile];
    const int ox = x<0 ? -1 : (x>=size.width  ? 1 : 0);
    const int oy = y<0 ? -1 : (y>=size.height ? 1 : 0);

    const int64_t tx = static_cast<int64_t>(tile%grid_width)+ox;
    const int64_t ty = static_cast<int64_t>(tile/grid_width)+oy;
    if(tx<0 || ty<0 || tx>=grid_width || ty>=static_cast<int64_t>(sizes.size()/grid_width)){
      return std::nullopt;
    }

    const size_t other = ty*grid_width+tx;
    if(sizes[other].empty()){
      return std::nullopt;
    }

    return Cell{
      other,
      ox==0 ? x : (ox<0 ? sizes[other].width -1 : 0),
      oy==0 ? y : (oy<0 ? sizes[other].height-1 : 0)
    };
  }

 private:
  std::vector<TileSize> sizes;
  int grid_width;
};

}
