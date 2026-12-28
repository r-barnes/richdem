/**
  @file
  @brief Depression-filling for DEMs which are divided into tiles

  This implements the algorithm of

      Barnes, R., 2016. Parallel priority-flood depression filling for trillion
      cell digital elevation models on desktops or clusters. Computers &
      Geosciences 96, 56–68. doi:10.1016/j.cageo.2016.07.001

  There are three steps:

    1. SummarizeTile() fills each tile on its own. It returns a summary whose size
       is proportional to the tile's perimeter.
    2. SolveTiles() uses all of the summaries to find out how high the water in
       each tile's watersheds rises.
    3. FinishTile() uses those levels to finish each tile.

  Tiles can be processed in any order, simultaneously, and on different machines:
  nothing here reads files or communicates. The result doesn't depend on the tiling:
  it is the same as that of FillDepressions().
*/
#pragma once

#include <richdem/common/Array2D.hpp>
#include <richdem/common/constants.hpp>
#include <richdem/common/grid_cell.hpp>

#include <algorithm>
#include <array>
#include <cstdint>
#include <functional>
#include <limits>
#include <map>
#include <queue>
#include <stdexcept>
#include <utility>
#include <vector>

namespace richdem::tiled {

///Identifies the watersheds of a tile
using watershed_t = uint32_t;

///Watershed of cells which are NoData or whose water reaches NoData without leaving
///the tile. Their elevations are final.
constexpr watershed_t OCEAN = 0;

///Lowest elevation at which water can move between two watersheds
template<class T>
struct Spill {
  watershed_t a = OCEAN;
  watershed_t b = OCEAN;
  T elevation   = 0;

  template<class Archive>
  void serialize(Archive &ar){ ar(a, b, elevation); }
};

///One side of a tile, from left to right or from top to bottom. Includes corners.
template<class T>
struct TileSide {
  std::vector<T> elevations;
  std::vector<watershed_t> watersheds;
  std::vector<uint8_t> is_nodata;

  template<class Archive>
  void serialize(Archive &ar){ ar(elevations, watersheds, is_nodata); }
};

///Everything that needs to be known about a tile to fill the other tiles
template<class T>
struct TileSummary {
  int32_t width  = 0;             ///< Zero indicates that there is no tile here
  int32_t height = 0;
  watershed_t watershed_count = 0; ///< Includes the ocean
  TileSide<T> top, bottom, left, right;
  std::vector<Spill<T>> spills;

  bool empty() const { return width==0; }

  template<class Archive>
  void serialize(Archive &ar){
    ar(width, height, watershed_count, top, bottom, left, right, spills);
  }

  ///Mirror the tile from left to right
  void flipHorizontal(){
    std::swap(left, right);
    reverse(top);
    reverse(bottom);
  }

  ///Mirror the tile from top to bottom
  void flipVertical(){
    std::swap(top, bottom);
    reverse(left);
    reverse(right);
  }

 private:
  static void reverse(TileSide<T> &side){
    std::reverse(side.elevations.begin(), side.elevations.end());
    std::reverse(side.watersheds.begin(), side.watersheds.end());
    std::reverse(side.is_nodata.begin(),  side.is_nodata.end());
  }
};

/**
  @brief Fill a tile as though water could leave through every cell of its perimeter

  @param[in,out] dem         A tile's elevations. Afterwards, these are the lowest
                             that they could be given what is known so far.
  @param[out]    watersheds  Watershed of each cell. Needed by FinishTile().

  @return A summary of the tile for use by SolveTiles()
*/
template<Topology topo, class T>
TileSummary<T> SummarizeTile(Array2D<T> &dem, Array2D<watershed_t> &watersheds){
  constexpr auto dx   = get_dx_for_topology<topo>();
  constexpr auto dy   = get_dy_for_topology<topo>();
  constexpr auto nmax = get_nmax_for_topology<topo>();

  constexpr watershed_t UNKNOWN = std::numeric_limits<watershed_t>::max();

  if(dem.empty())
    throw std::invalid_argument("Tiles must have at least one cell!");

  watersheds.resize(dem.width(), dem.height());
  watersheds.setAll(UNKNOWN);

  TileSummary<T> ret;
  ret.width           = dem.width();
  ret.height          = dem.height();
  ret.watershed_count = OCEAN+1;

  GridCellZ_pq<T> open;             //Cells whose levels are higher than the water's
  std::queue<GridCellZ<T>> pit;     //Cells which are at the same level as the water

  //Water can leave the tile through its perimeter and can always leave through NoData
  for(int y=0;y<dem.height();y++)
  for(int x=0;x<dem.width();x++){
    if(dem.isNoData(x,y)){
      watersheds(x,y) = OCEAN;
      continue;
    }
    bool by_nodata = false;
    for(int n=1;n<=nmax && !by_nodata;n++)
      by_nodata = dem.inGrid(x+dx[n],y+dy[n]) && dem.isNoData(x+dx[n],y+dy[n]);
    if(by_nodata)
      watersheds(x,y) = OCEAN;
    if(by_nodata || dem.isEdgeCell(x,y))
      open.emplace(x, y, dem(x,y));
  }

  std::map<std::pair<watershed_t,watershed_t>, T> spills;

  while(!open.empty() || !pit.empty()){
    GridCellZ<T> c;
    if(!pit.empty()){
      c = pit.front();
      pit.pop();
    } else {
      c = open.top();
      open.pop();
    }

    //Water hasn't reached this part of the perimeter from elsewhere in the tile
    if(watersheds(c.x,c.y)==UNKNOWN)
      watersheds(c.x,c.y) = ret.watershed_count++;

    const auto here = watersheds(c.x,c.y);

    for(int n=1;n<=nmax;n++){
      const int nx = c.x+dx[n];
      const int ny = c.y+dy[n];
      if(!dem.inGrid(nx,ny) || dem.isNoData(nx,ny))
        continue;

      auto &there = watersheds(nx,ny);
      if(there==UNKNOWN){
        there = here;
        //Cells of the perimeter are already in the queue
        if(dem.isEdgeCell(nx,ny))
          continue;
        if(dem(nx,ny)<=c.z){
          dem(nx,ny) = c.z;
          pit.emplace(nx, ny, c.z);
        } else {
          open.emplace(nx, ny, dem(nx,ny));
        }
      } else if(there!=here){
        const auto elevation = std::max(c.z, dem(nx,ny));
        const auto [spill, is_new] = spills.try_emplace(std::minmax(here,there), elevation);
        if(!is_new)
          spill->second = std::min(spill->second, elevation);
      }
    }
  }

  ret.spills.reserve(spills.size());
  for(const auto &[pair, elevation]: spills)
    ret.spills.push_back({pair.first, pair.second, elevation});

  const auto add = [&](TileSide<T> &side, const int x, const int y){
    side.elevations.push_back(dem(x,y));
    side.watersheds.push_back(watersheds(x,y));
    side.is_nodata.push_back(dem.isNoData(x,y));
  };
  for(int x=0;x<dem.width();x++){
    add(ret.top,    x, 0);
    add(ret.bottom, x, dem.height()-1);
  }
  for(int y=0;y<dem.height();y++){
    add(ret.left,  0,             y);
    add(ret.right, dem.width()-1, y);
  }

  return ret;
}

/**
  @brief Determine the level of the water in every watershed

  @param[in] tiles       Summary of each tile. The tiles are ordered from left to right
                         and then from top to bottom. Empty summaries mark missing
                         tiles, which water can drain into. Tiles in the same row must
                         have the same height. Tiles in the same column must have the
                         same width.
  @param[in] grid_width  Number of tiles in each row

  @return For each tile, the level of each of its watersheds, for use by FinishTile()
*/
template<Topology topo, class T>
std::vector<std::vector<T>> SolveTiles(const std::vector<TileSummary<T>> &tiles, const int grid_width){
  constexpr auto dx   = get_dx_for_topology<topo>();
  constexpr auto dy   = get_dy_for_topology<topo>();
  constexpr auto nmax = get_nmax_for_topology<topo>();

  if(grid_width<=0 || tiles.size()%grid_width!=0)
    throw std::invalid_argument("The number of tiles must be a multiple of the number in each row!");
  const int grid_height = tiles.size()/grid_width;

  //Check that the tiles fit together
  std::vector<int> widths(grid_width), heights(grid_height);
  for(int ty=0;ty<grid_height;ty++)
  for(int tx=0;tx<grid_width;tx++){
    const auto &tile = tiles[ty*grid_width+tx];
    if(tile.empty())
      continue;
    if(widths [tx]==0) widths [tx] = tile.width;
    if(heights[ty]==0) heights[ty] = tile.height;
    if(widths[tx]!=tile.width || heights[ty]!=tile.height)
      throw std::invalid_argument("Tiles in the same row or column must have the same height or width!");
  }

  //Give each watershed an identifier which is unique amongst all of the tiles. The
  //tiles share the ocean.
  std::vector<uint64_t> offsets(tiles.size());
  uint64_t count = OCEAN+1;
  for(size_t t=0;t<tiles.size();t++){
    offsets[t] = count-1;
    if(!tiles[t].empty())
      count += tiles[t].watershed_count-1;
  }
  const auto global = [&](const size_t tile, const watershed_t w) -> uint64_t {
    return w==OCEAN ? OCEAN : offsets[tile]+w;
  };

  struct Edge {
    uint64_t to;
    T elevation;
  };
  std::vector<std::vector<Edge>> graph(count);
  const auto link = [&](const uint64_t a, const uint64_t b, const T elevation){
    if(a==b)
      return;
    graph[a].push_back({b, elevation});
    graph[b].push_back({a, elevation});
  };

  struct Cell {
    T elevation;
    uint64_t watershed;
    bool is_nodata;
  };
  //Get a cell of a tile's perimeter
  const auto cell = [&](const size_t tile, const int x, const int y) -> Cell {
    const auto &t = tiles[tile];
    const auto get = [&](const TileSide<T> &side, const int i) -> Cell {
      return {side.elevations[i], global(tile, side.watersheds[i]), side.is_nodata[i]!=0};
    };
    if(y==0)          return get(t.top,    x);
    if(y==t.height-1) return get(t.bottom, x);
    if(x==0)          return get(t.left,   y);
    return get(t.right, y);
  };

  for(int ty=0;ty<grid_height;ty++)
  for(int tx=0;tx<grid_width;tx++){
    const size_t this_tile = ty*grid_width+tx;
    const auto &tile = tiles[this_tile];
    if(tile.empty())
      continue;

    for(const auto &s: tile.spills)
      link(global(this_tile, s.a), global(this_tile, s.b), s.elevation);

    //Link a cell of the perimeter to its neighbours in other tiles
    const auto link_cell = [&](const int x, const int y){
      const auto c = cell(this_tile, x, y);
      if(c.is_nodata)
        return;
      for(int n=1;n<=nmax;n++){
        const int nx = x+dx[n];
        const int ny = y+dy[n];
        const int ox = nx<0 ? -1 : (nx>=tile.width  ? 1 : 0);
        const int oy = ny<0 ? -1 : (ny>=tile.height ? 1 : 0);
        if(ox==0 && oy==0)
          continue;

        const int ntx = tx+ox;
        const int nty = ty+oy;
        const bool in_grid = 0<=ntx && ntx<grid_width && 0<=nty && nty<grid_height;
        const size_t other_tile = in_grid ? nty*grid_width+ntx : 0;
        if(!in_grid || tiles[other_tile].empty()){
          link(c.watershed, OCEAN, c.elevation);
          continue;
        }

        const auto &other = tiles[other_tile];
        const auto o = cell(
          other_tile,
          ox==0 ? nx : (ox<0 ? other.width -1 : 0),
          oy==0 ? ny : (oy<0 ? other.height-1 : 0)
        );
        if(o.is_nodata)
          link(c.watershed, OCEAN, c.elevation);
        else if(this_tile<other_tile) //The other tile doesn't need to do this again
          link(c.watershed, o.watershed, std::max(c.elevation, o.elevation));
      }
    };
    for(int x=0;x<tile.width;x++){
      link_cell(x, 0);
      if(tile.height>1)
        link_cell(x, tile.height-1);
    }
    for(int y=1;y<tile.height-1;y++){
      link_cell(0, y);
      if(tile.width>1)
        link_cell(tile.width-1, y);
    }
  }

  //Priority-Flood the watersheds, starting from the ocean
  std::vector<T> levels(count);
  std::vector<uint8_t> visited(count, false);
  using Node = std::pair<T, uint64_t>;
  std::priority_queue<Node, std::vector<Node>, std::greater<Node>> open;
  open.emplace(std::numeric_limits<T>::lowest(), OCEAN);
  while(!open.empty()){
    const auto [level, w] = open.top();
    open.pop();
    if(visited[w])
      continue;
    visited[w] = true;
    levels[w]  = level;
    for(const auto &e: graph[w])
      if(!visited[e.to])
        open.emplace(std::max(level, e.elevation), e.to);
  }

  std::vector<std::vector<T>> ret(tiles.size());
  for(size_t t=0;t<tiles.size();t++)
    for(watershed_t w=0;w<tiles[t].watershed_count;w++)
      ret[t].push_back(levels[global(t, w)]);
  return ret;
}

/**
  @brief Finish filling a tile

  @param[in,out] dem         Elevations from SummarizeTile()
  @param[in]     watersheds  Watersheds from SummarizeTile()
  @param[in]     levels      This tile's levels from SolveTiles()
*/
template<class T>
void FinishTile(Array2D<T> &dem, const Array2D<watershed_t> &watersheds, const std::vector<T> &levels){
  for(auto i=dem.i0();i<dem.size();i++)
    if(watersheds(i)!=OCEAN)
      dem(i) = std::max(dem(i), levels.at(watersheds(i)));
}

}
