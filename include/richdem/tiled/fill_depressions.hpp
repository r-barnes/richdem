/**
  @file
  @brief Depression-filling for DEMs which are divided into tiles

  This implements the algorithm of

      Barnes, R., 2016. Parallel priority-flood depression filling for trillion
      cell digital elevation models on desktops or clusters. Computers &
      Geosciences 96, 56–68. doi:10.1016/j.cageo.2016.07.001

  There are three steps:

    1. summarize_fill() fills each tile on its own. It returns a summary whose size
       is proportional to the tile's perimeter.
    2. solve_fill() uses all of the summaries to find out how high the water in
       each tile's watersheds rises.
    3. finish_fill() uses those levels to finish each tile.

  Tiles can be processed in any order, simultaneously, and on different machines:
  nothing here reads files or communicates. The result doesn't depend on the tiling:
  it is the same as that of fill_depressions_in_place().
*/
#pragma once

#include <richdem/common/array2d.hpp>
#include <richdem/common/constants.hpp>
#include <richdem/common/grid_cell.hpp>
#include <richdem/tiled/layout.hpp>

#include <algorithm>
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

///Everything that needs to be known about a tile to fill the other tiles. The vectors
///`elevations`, `watersheds`, and `is_nodata` have one element for each cell of the
///tile's perimeter; see TileSize.
template<class T>
struct FillSummary {
  TileSize size;
  std::vector<T> elevations;
  std::vector<watershed_t> watersheds;
  std::vector<uint8_t> is_nodata;
  std::vector<Spill<T>> spills;
  watershed_t watershed_count = 0; ///< Includes the ocean

  ///Mirror the tile from left to right and/or from top to bottom
  void flip(const bool flip_x, const bool flip_y){
    elevations = size.flip(elevations, flip_x, flip_y);
    watersheds = size.flip(watersheds, flip_x, flip_y);
    is_nodata  = size.flip(is_nodata,  flip_x, flip_y);
  }

  template<class Archive>
  void serialize(Archive &ar){
    ar(size, elevations, watersheds, is_nodata, spills, watershed_count);
  }
};

/**
  @brief Fill a tile as though water could leave through every cell of its perimeter

  @param[in,out] dem         A tile's elevations. Afterwards, these are the lowest
                             that they could be given what is known so far.
  @param[out]    watersheds  Watershed of each cell. Needed by finish_fill().

  @return A summary of the tile for use by solve_fill()
*/
template<Topology topo, class T>
FillSummary<T> summarize_fill(Array2D<T> &dem, Array2D<watershed_t> &watersheds){
  constexpr auto dx   = get_dx_for_topology<topo>();
  constexpr auto dy   = get_dy_for_topology<topo>();
  constexpr auto nmax = get_nmax_for_topology<topo>();

  constexpr watershed_t UNKNOWN = std::numeric_limits<watershed_t>::max();

  if(dem.empty()){
    throw std::invalid_argument("Tiles must have at least one cell!");
  }

  watersheds.resize(dem.width(), dem.height());
  watersheds.set_all(UNKNOWN);

  FillSummary<T> ret;
  ret.size            = {dem.width(), dem.height()};
  ret.watershed_count = OCEAN+1;

  //The level of a cell is the elevation to which it is filled. If a cell is at least as
  //high as a neighbour whose level is known, then its level is its own elevation. We can
  //therefore climb slopes without using the priority queue, which is slow. See: Zhou, G.,
  //Sun, Z., Fu, S., 2016. An efficient variant of the Priority-Flood algorithm for
  //filling depressions in raster digital elevation models. Computers & Geosciences 90,
  //87–96. doi:10.1016/j.cageo.2016.02.021
  GridCellZ_pq<T> open;             //Cells which may be the way into a depression
  std::queue<GridCellZ<T>> ready;   //Cells whose level was just found

  //Whether a cell is the lowest way found so far of reaching an unvisited neighbour. If
  //not, another cell will take care of the neighbour.
  const auto is_lowest_way = [&](const T level, const int nx, const int ny){
    for(int n=1;n<=nmax;n++){
      const int x = nx+dx[n];
      const int y = ny+dy[n];
      if(dem.in_grid(x,y) && !dem.is_no_data(x,y) && watersheds(x,y)!=UNKNOWN && dem(x,y)<level){
        return false;
      }
    }
    return true;
  };

  //Water can leave the tile through its perimeter and can always leave through NoData
  for(int y=0;y<dem.height();y++)
  for(int x=0;x<dem.width();x++){
    if(dem.is_no_data(x,y)){
      watersheds(x,y) = OCEAN;
      continue;
    }
    bool by_nodata = false;
    for(int n=1;n<=nmax && !by_nodata;n++)
      by_nodata = dem.in_grid(x+dx[n],y+dy[n]) && dem.is_no_data(x+dx[n],y+dy[n]);
    if(by_nodata){
      watersheds(x,y) = OCEAN;
    }
    if(by_nodata || dem.is_edge_cell(x,y)){
      open.emplace(x, y, dem(x,y));
    }
  }

  std::map<std::pair<watershed_t,watershed_t>, T> spills;

  while(!open.empty()){
    const T water = open.top().z; //All unvisited cells have at least this level
    ready.push(open.top());
    open.pop();

    while(!ready.empty()){
      const auto c = ready.front();
      ready.pop();

      //Water hasn't reached this part of the perimeter from elsewhere in the tile
      if(watersheds(c.x,c.y)==UNKNOWN){
        watersheds(c.x,c.y) = ret.watershed_count++;
      }

      const auto here = watersheds(c.x,c.y);
      bool wait       = false;

      for(int n=1;n<=nmax;n++){
        const int nx = c.x+dx[n];
        const int ny = c.y+dy[n];
        if(!dem.in_grid(nx,ny) || dem.is_no_data(nx,ny)){
          continue;
        }

        auto &there = watersheds(nx,ny);
        if(there==UNKNOWN){
          if(dem(nx,ny)<c.z){
            if(c.z>water){ //There may be a lower way to reach the neighbour
              wait = wait || is_lowest_way(c.z, nx, ny);
              continue;
            }
            dem(nx,ny) = c.z;
          }
          there = here;
          ready.emplace(nx, ny, dem(nx,ny));
        } else if(there!=here){
          const auto elevation = std::max(c.z, dem(nx,ny));
          const auto [spill, is_new] = spills.try_emplace(std::minmax(here,there), elevation);
          if(!is_new){
            spill->second = std::min(spill->second, elevation);
          }
        }
      }

      if(wait){
        open.push(c);
      }
    }
  }

  ret.spills.reserve(spills.size());
  for(const auto &[pair, elevation]: spills)
    ret.spills.push_back({pair.first, pair.second, elevation});

  ret.size.for_perimeter([&](const int x, const int y){
    ret.elevations.push_back(dem(x,y));
    ret.watersheds.push_back(watersheds(x,y));
    ret.is_nodata.push_back(dem.is_no_data(x,y));
  });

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

  @return For each tile, the level of each of its watersheds, for use by finish_fill()
*/
template<Topology topo, class T>
std::vector<std::vector<T>> solve_fill(const std::vector<FillSummary<T>> &tiles, const int grid_width){
  constexpr auto dx   = get_dx_for_topology<topo>();
  constexpr auto dy   = get_dy_for_topology<topo>();
  constexpr auto nmax = get_nmax_for_topology<topo>();

  std::vector<TileSize> sizes;
  for(const auto &tile: tiles)
    sizes.push_back(tile.size);
  const TileLayout layout(sizes, grid_width);

  //Give each watershed an identifier which is unique amongst all of the tiles. The
  //tiles share the ocean.
  std::vector<uint64_t> offsets(tiles.size());
  uint64_t count = OCEAN+1;
  for(size_t t=0;t<tiles.size();t++){
    offsets[t] = count-1;
    if(!tiles[t].size.empty()){
      count += tiles[t].watershed_count-1;
    }
  }
  const auto global = [&](const size_t tile, const watershed_t w) -> uint64_t {
    return w==OCEAN ? OCEAN : offsets[tile]+w;
  };

  struct Edge {
    uint64_t to;
    T elevation;
  };
  std::vector<std::vector<Edge>> graph(count);
  const auto add_edge = [&](const uint64_t from, const uint64_t to, const T elevation){
    //Neighbouring cells usually link the same two watersheds: only the lowest matters
    auto &edges = graph[from];
    if(!edges.empty() && edges.back().to==to){
      edges.back().elevation = std::min(edges.back().elevation, elevation);
    } else {
      edges.push_back({to, elevation});
    }
  };
  const auto link = [&](const uint64_t a, const uint64_t b, const T elevation){
    if(a==b){
      return;
    }
    add_edge(a, b, elevation);
    add_edge(b, a, elevation);
  };

  for(size_t t=0;t<tiles.size();t++){
    const auto &tile = tiles[t];

    for(const auto &s: tile.spills)
      link(global(t, s.a), global(t, s.b), s.elevation);

    //Link the cells of the perimeter to their neighbours in other tiles
    tile.size.for_perimeter([&](const int x, const int y){
      const auto i = tile.size.index(x,y);
      if(tile.is_nodata[i]){
        return;
      }
      const auto here      = global(t, tile.watersheds[i]);
      const auto elevation = tile.elevations[i];

      for(int n=1;n<=nmax;n++){
        const int nx = x+dx[n];
        const int ny = y+dy[n];
        if(0<=nx && nx<tile.size.width && 0<=ny && ny<tile.size.height){
          continue;
        }

        const auto other = layout.outside(t, nx, ny);
        if(!other){
          link(here, OCEAN, elevation);
          continue;
        }

        const auto &otile = tiles[other->tile];
        const auto oi     = otile.size.index(other->x, other->y);
        if(otile.is_nodata[oi]){
          link(here, OCEAN, elevation);
        } else if(t<other->tile){ //The other tile doesn't need to do this again
          link(here, global(other->tile, otile.watersheds[oi]), std::max(elevation, otile.elevations[oi]));
        }
      }
    });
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
    if(visited[w]){
      continue;
    }
    visited[w] = true;
    levels[w]  = level;
    for(const auto &e: graph[w])
      if(!visited[e.to]){
        open.emplace(std::max(level, e.elevation), e.to);
      }
  }

  std::vector<std::vector<T>> ret(tiles.size());
  for(size_t t=0;t<tiles.size();t++)
    for(watershed_t w=0;w<tiles[t].watershed_count;w++)
      ret[t].push_back(levels[global(t, w)]);
  return ret;
}

/**
  @brief Finish filling a tile

  @param[in,out] dem         Elevations from summarize_fill()
  @param[in]     watersheds  Watersheds from summarize_fill()
  @param[in]     levels      This tile's levels from solve_fill()
*/
template<class T>
void finish_fill(Array2D<T> &dem, const Array2D<watershed_t> &watersheds, const std::vector<T> &levels){
  for(auto i=dem.i0();i<dem.size();i++)
    if(watersheds(i)!=OCEAN){
      dem(i) = std::max(dem(i), levels.at(watersheds(i)));
    }
}

}
