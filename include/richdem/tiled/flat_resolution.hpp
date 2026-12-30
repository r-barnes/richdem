/**
  @file
  @brief D8 flow directions, including those of flats, for DEMs which are divided into tiles

  This gives the same flow directions as resolve_flats_flowdirs() does for the whole DEM.
  See:

      Barnes, R., Lehman, C., Mulla, D., 2014a. An efficient assignment of drainage
      direction over flat surfaces in raster digital elevation models. Computers &
      Geosciences 62, 128–135. doi:10.1016/j.cageo.2013.01.009

  That algorithm directs flow using two breadth-first searches over each flat's cells,
  which are those without a lower neighbour:

    * `towards`: One more than the distance to the nearest _low edge_. This is a cell at
      the elevation of the flat which has somewhere to drain to.
    * `away`:    One more than the distance to the nearest cell of the flat which has a
      higher neighbour.

  A flat's cells flow to the neighbour with the least `2*towards-away`, or to a low edge
  if they're next to one. (The original also adds the maximum of `away` to each flat's
  cells so that increments are positive. This doesn't affect the directions.) We therefore
  need to find distances in a graph which is spread across tiles.

  Call the perimeter of a tile _ring 0_ and the cells just inside of it _ring 1_. There
  are three steps:

    1. summarize_flats() looks at one tile. Whether a cell of ring 0 is part of a flat
       depends on other tiles, but everything about the cells inside of it is known. The
       summary has the elevations of rings 0 and 1, the distances from ring 1 to edges of
       flats inside of ring 0, and the distances between the cells of ring 1 when walking
       through flats inside of ring 0. Its size is usually proportional to the tile's
       perimeter; boundary_distances.hpp explains how, and what the exceptions are.
    2. solve_flats() uses all of the summaries to find `towards` and `away` for the cells
       of every ring 0. Paths between tiles alternate between single steps to or from ring
       0 and excursions within ring 1, whose lengths are known, so this is exact.
    3. finish_flats() searches each tile again, starting from the values in ring 0. All
       paths into a tile pass through these, so this gives the final values.

  Tiles can be processed in any order, simultaneously, and on different machines:
  nothing here reads files or communicates. The result doesn't depend on the tiling, and
  each tile is processed twice no matter how many tiles a flat covers.

  For a tile with N cells, P of which are on its perimeter, finish_flats() takes O(N) time.
  summarize_flats() takes O(N) time and also needs that of boundary_distances(). If a tile
  is covered by a flat with holes, this has been measured to grow as about N^1.5. In
  solve_flats(), considering all of the
  excursions could also take O(P^2) time for each tile, but RegionSearch avoids most of
  this work.
*/
#pragma once

#include <richdem/common/array2d.hpp>
#include <richdem/common/constants.hpp>
#include <richdem/common/radix_heap.hpp>
#include <richdem/flowmet/elevation_drop.hpp>
#include <richdem/tiled/boundary_distances.hpp>
#include <richdem/tiled/layout.hpp>

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <optional>
#include <stdexcept>
#include <utility>
#include <vector>

namespace richdem::tiled {

///Value of `towards` and `away` if there isn't a path to a suitable edge
///
///A flat can cover many tiles, so paths may be longer than any one tile allows. Only
///distances within a tile's regions are stored using fewer bits.
constexpr int64_t FLAT_UNREACHED = std::numeric_limits<int64_t>::max();

///Everything that needs to be known about a tile to resolve flats in other tiles.
///The vectors have one element for each cell of a ring; see TileSize.
template<class T>
struct FlatSummary {
  static constexpr uint8_t NO_DATA = 1; ///< The cell is NoData
  static constexpr uint8_t DRAINS  = 2; ///< The cell has a lower or NoData neighbour in the tile

  TileSize size;
  std::vector<T>       elevations0; ///< Of ring 0
  std::vector<uint8_t> flags0;
  std::vector<T>       elevations1; ///< Of ring 1
  std::vector<uint8_t> flags1;
  std::vector<int64_t> towards1;    ///< Considering only cells inside of ring 0
  std::vector<int64_t> away1;       ///< Considering only paths inside of ring 0
  std::vector<RegionDistances> regions; ///< Distances between cells of ring 1

  ///Dimensions of the part of the tile whose perimeter is ring 1
  TileSize inner() const {
    return (size.width>2 && size.height>2) ? TileSize{size.width-2, size.height-2} : TileSize{};
  }

  template<class Archive>
  void serialize(Archive &ar){
    ar(size, elevations0, flags0, elevations1, flags1, towards1, away1, regions);
  }
};

///What a tile needs to know about the others to resolve its flats
template<class T>
struct FlatSolution {
  TileSize size;                    ///< Dimensions of the tile
  uint8_t dem_edges = 0;            ///< Sides of the tile which are edges of the DEM: GRID_LEFT, &c

  std::vector<int64_t> towards;     ///< Of the tile's perimeter
  std::vector<int64_t> away;

  //The halo is the cells of other tiles which surround this one. It's the perimeter of a
  //tile which is larger by one cell on each side.
  std::vector<T>       halo_elevations;
  std::vector<uint8_t> halo_is_nodata; ///< Also true where there isn't a cell
  std::vector<int64_t> halo_towards;
  std::vector<int64_t> halo_away;

  template<class Archive>
  void serialize(Archive &ar){
    ar(size, dem_edges, towards, away, halo_elevations, halo_is_nodata, halo_towards, halo_away);
  }
};

namespace flat_resolution_detail {

/**
  @brief Breadth-first search from many cells, each of which has its own initial value

  @param[in]     stride  Width of the grid
  @param[in]     flat    Cells which may be entered. None can be on the edge of the grid.
  @param[in]     seeds   Cells to start from
  @param[in,out] values  Initial values of the seeds; FLAT_UNREACHED elsewhere in the flats
*/
inline void spread_distances(
  const int64_t               stride,
  const std::vector<uint8_t> &flat,
  std::vector<int64_t>        seeds,
  std::vector<int64_t>       &values
){
  std::sort(seeds.begin(), seeds.end(), [&](const int64_t a, const int64_t b){ return values[a]<values[b]; });

  std::vector<int64_t> current, next;
  size_t  s = 0;
  int64_t d = 0;
  while(!current.empty() || s<seeds.size()){
    if(current.empty()){
      d = std::max(d, values[seeds[s]]);
    }
    for(;s<seeds.size() && values[seeds[s]]<=d;s++)
      if(values[seeds[s]]==d){ //Otherwise, a shorter path was found and we've been here
        current.push_back(seeds[s]);
      }
    for(const auto c: current)
    for(int n=1;n<=8;n++){
      const auto nc = c+d8y[n]*stride+d8x[n];
      if(flat[nc] && values[nc]>d+1){
        values[nc] = d+1;
        next.push_back(nc);
      }
    }
    current.swap(next);
    next.clear();
    d++;
  }
}

/**
  @brief The cells of one region of ring 1 during a search using Dijkstra's algorithm

  When a path enters the region at terminal `i`, we need to compare the current value of
  every terminal `j` to that of `i` plus the distance `D(i,j)`. Three things make this fast:

    * Paths usually enter the region near to where the last one did. We hold the row of `D`
      that was used last and update it using only the entries between it and the next one.
    * Terminals are divided into blocks. For each, we know the least distance in the current
      row and the greatest value of a terminal, so we can skip blocks which can't improve.
    * A terminal's value may improve many times before it's final. So, only the best terminal
      of each block is in the queue.
*/
class RegionSearch {
 private:
  static constexpr int BLOCK = 32;

  struct Block {
    int64_t highest = FLAT_UNREACHED; ///< No key in the block is greater than this
    int64_t queued  = FLAT_UNREACHED; ///< Least value which isn't final. The queue has this.
    int32_t sum     = 0;              ///< Of the block's part of `steps`
    int32_t lowest  = 0;              ///< Least partial sum of the block's part of `steps`
    bool    stale   = true;           ///< Whether `sum` and `lowest` need to be recalculated
  };

  const CompactDistanceMatrix *dist;
  int row = -1;                       ///< Row of the matrix which `steps` describes; -1 is all zeros
  std::vector<int32_t> steps;         ///< Differences between successive elements of the row
  //Twice the terminal's value, plus one if the value came from outside of the region. If it
  //came from within, then the values of the other terminals already account for it.
  std::vector<int64_t> keys;
  std::vector<Block>   blocks;

  int block_end(const int b) const { return std::min<int>(keys.size(), (b+1)*BLOCK); }

  void change_steps(const int i, const int sign){
    for(uint32_t e=(i==0 ? 0 : dist->row_end[i-1]);e<dist->row_end[i];e++){
      const auto &entry = dist->entries[e];
      steps[entry.col] += sign*entry.val;
      blocks[entry.col/BLOCK].stale = true;
    }
  }

  void go_to_row(const int i){
    while(row<i)
      change_steps(++row, 1);
    while(row>i)
      change_steps(row--, -1);
  }

 public:
  ///`dist0` must outlive this
  explicit RegionSearch(const CompactDistanceMatrix &dist0) :
    dist(&dist0),
    steps(dist0.size(), 0),
    keys(dist0.size(), FLAT_UNREACHED),
    blocks((dist0.size()+BLOCK-1)/BLOCK)
  {}

  int block_count() const { return blocks.size(); }
  static int block_of(const int j){ return j/BLOCK; }

  int64_t value(const int j) const { return keys[j]==FLAT_UNREACHED ? FLAT_UNREACHED : keys[j]/2; }

  ///Offer a terminal a value before the search begins
  void initialize(const int j, const int64_t value, const bool from_outside){
    if(value<this->value(j)){
      keys[j]      = 2*value+from_outside;
      auto &queued = blocks[block_of(j)].queued;
      queued       = std::min(queued, value);
    }
  }

  ///The value for which a block is in the queue, or FLAT_UNREACHED
  int64_t queued(const int b) const { return blocks[b].queued; }

  ///Offer a terminal a value from outside of the region. Returns true if its block needs to
  ///be added to the queue.
  bool enter(const int j, const int64_t value){
    if(value>=this->value(j)){
      return false;
    }
    keys[j]     = 2*value+1;
    auto &block = blocks[block_of(j)];
    if(value>=block.queued){
      return false;
    }
    block.queued = value;
    return true;
  }

  ///Find the terminals of a block whose value is `d`, which is now final. Afterwards, the
  ///block needs to be added to the queue again unless queued() is FLAT_UNREACHED.
  void take(const int b, const int64_t d, std::vector<int> &terminals){
    terminals.clear();
    auto &queued = blocks[b].queued;
    queued       = FLAT_UNREACHED;
    for(int j=b*BLOCK;j<block_end(b);j++){
      const auto v = value(j);
      if(v==d){
        terminals.push_back(j);
      } else if(v>d){
        queued = std::min(queued, v);
      }
    }
  }

  ///Offer values to the other terminals using paths from terminal `i` within the region.
  ///Calls `add_to_queue(block, value)` for blocks which need to be added to the queue.
  template<class F>
  void expand(const int i, const F add_to_queue){
    if(keys[i]%2==0){
      return;
    }
    const auto d = value(i);
    go_to_row(i);

    auto before = d; //Value offered to the last terminal of the previous block
    for(int b=0;b<block_count();b++){
      auto &block = blocks[b];
      if(block.stale){
        block.sum    = 0;
        block.lowest = std::numeric_limits<int32_t>::max();
        for(int j=b*BLOCK;j<block_end(b);j++){
          block.sum   += steps[j];
          block.lowest = std::min(block.lowest, block.sum);
        }
        block.stale = false;
      }

      if(2*(before+block.lowest)<block.highest){
        auto offer    = before;
        auto best     = block.queued;
        block.highest = 0;
        for(int j=b*BLOCK;j<block_end(b);j++){
          offer += steps[j];
          if(2*offer<keys[j]){
            if(offer<value(j)){
              best = std::min(best, offer);
            }
            keys[j] = 2*offer;
          }
          block.highest = std::max(block.highest, keys[j]);
        }
        if(best<block.queued){
          block.queued = best;
          add_to_queue(b, best);
        }
      }
      before += block.sum;
    }
  }
};

}

/**
  @brief Condense a tile into what other tiles need to know about it

  @param[in] dem  Elevations of a tile. Fill depressions first.

  @return A summary of the tile for use by solve_flats()
*/
template<class T>
FlatSummary<T> summarize_flats(const Array2D<T> &dem){
  using Summary = FlatSummary<T>;

  if(dem.empty()){
    throw std::invalid_argument("Tiles must have at least one cell!");
  }

  const int width  = dem.width();
  const int height = dem.height();

  Summary ret;
  ret.size = {width, height};

  Array2D<uint8_t> flags(width, height, 0);
  for(int y=0;y<height;y++)
  for(int x=0;x<width;x++){
    if(dem.is_no_data(x,y)){
      flags(x,y) = Summary::NO_DATA;
      continue;
    }
    for(int n=1;n<=8;n++){
      const int nx = x+d8x[n];
      const int ny = y+d8y[n];
      if(dem.in_grid(nx,ny) && (dem.is_no_data(nx,ny) || dem(nx,ny)<dem(x,y))){
        flags(x,y) = Summary::DRAINS;
        break;
      }
    }
  }

  ret.size.for_perimeter([&](const int x, const int y){
    ret.elevations0.push_back(dem(x,y));
    ret.flags0.push_back(flags(x,y));
  });

  const auto inner = ret.inner();
  if(inner.empty()){
    return ret;
  }

  //From here on, only cells inside of ring 0 can be part of a flat. NaN can be present
  //without being NoData. It isn't equal to anything, so it isn't part of a flat. This means
  //that cells of flats which are next to each other always have the same elevation.
  const auto index = [&](const int x, const int y){ return static_cast<int64_t>(y)*width+x; };
  std::vector<uint8_t> flat   (index(0,height), false);
  std::vector<int64_t> towards(index(0,height), FLAT_UNREACHED);
  std::vector<int64_t> away   (index(0,height), FLAT_UNREACHED);
  std::vector<int64_t> low, high;

  for(int y=1;y<height-1;y++)
  for(int x=1;x<width-1;x++)
    flat[index(x,y)] = flags(x,y)==0 && dem(x,y)==dem(x,y);

  for(int y=1;y<height-1;y++)
  for(int x=1;x<width-1;x++){
    const auto i = index(x,y);
    if(!flat[i]){
      continue;
    }
    for(int n=1;n<=8;n++){
      const int nx = x+d8x[n];
      const int ny = y+d8y[n];
      if(dem(nx,ny)>dem(x,y)){
        away[i] = 1;
      } else if(dem(nx,ny)==dem(x,y) && !dem.is_edge_cell(nx,ny) && !flat[index(nx,ny)]){
        towards[i] = 2; //The neighbour is a low edge, for which this is 1
      }
    }
    if(towards[i]!=FLAT_UNREACHED){
      low.push_back(i);
    }
    if(away[i]!=FLAT_UNREACHED){
      high.push_back(i);
    }
  }

  flat_resolution_detail::spread_distances(width, flat, std::move(low),  towards);
  flat_resolution_detail::spread_distances(width, flat, std::move(high), away);

  inner.for_perimeter([&](const int x, const int y){
    ret.elevations1.push_back(dem(x+1,y+1));
    ret.flags1     .push_back(flags(x+1,y+1));
    ret.towards1   .push_back(towards[index(x+1,y+1)]);
    ret.away1      .push_back(away   [index(x+1,y+1)]);
  });

  //Finding the distances needs a lot of memory
  std::vector<int64_t>().swap(towards);
  std::vector<int64_t>().swap(away);
  flags.clear();

  ret.regions = boundary_distances(inner, [&](const int x, const int y){ return flat[index(x+1,y+1)]!=0; });

  return ret;
}

/**
  @brief Determine how far the perimeter of each tile is from the edges of flats

  @param[in] tiles       Summary of each tile. The tiles are ordered from left to right
                         and then from top to bottom. Empty summaries mark missing
                         tiles, which water can drain into. Tiles in the same row must
                         have the same height. Tiles in the same column must have the
                         same width.
  @param[in] grid_width  Number of tiles in each row

  @return What each tile needs to know for finish_flats()
*/
template<class T>
std::vector<FlatSolution<T>> solve_flats(const std::vector<FlatSummary<T>> &tiles, const int grid_width){
  using Summary = FlatSummary<T>;

  std::vector<TileSize> sizes;
  for(const auto &tile: tiles)
    sizes.push_back(tile.size);
  const TileLayout layout(sizes, grid_width);

  //Cells are numbered by tile. All of the ring 0s come before all of the ring 1s.
  std::vector<uint64_t> first0 = {0};
  for(const auto &tile: tiles)
    first0.push_back(first0.back()+tile.size.perimeter());
  const uint64_t count0 = first0.back();
  std::vector<uint64_t> first1 = {count0};
  for(const auto &tile: tiles)
    first1.push_back(first1.back()+tile.inner().perimeter());
  const uint64_t count = first1.back();

  struct Cell {
    size_t   tile;
    int      ring;
    uint32_t index; ///< Within the ring
  };

  //Find a cell of one of the rings using coordinates relative to a tile. It may be in
  //another tile.
  const auto locate = [&](size_t t, int x, int y) -> std::optional<Cell> {
    const auto &size = tiles[t].size;
    if(x<0 || y<0 || x>=size.width || y>=size.height){
      const auto other = layout.outside(t, x, y);
      if(!other){
        return std::nullopt;
      }
      return Cell{other->tile, 0, tiles[other->tile].size.index(other->x, other->y)};
    }
    if(size.on_perimeter(x,y)){
      return Cell{t, 0, size.index(x,y)};
    }
    const auto inner = tiles[t].inner();
    if(inner.on_perimeter(x-1,y-1)){
      return Cell{t, 1, inner.index(x-1,y-1)};
    }
    return std::nullopt; //Deeper within the tile
  };

  const auto id        = [&](const Cell &c){ return (c.ring==0 ? first0 : first1)[c.tile]+c.index; };
  const auto elevation = [&](const Cell &c){ return c.ring==0 ? tiles[c.tile].elevations0[c.index] : tiles[c.tile].elevations1[c.index]; };
  const auto flags     = [&](const Cell &c){ return c.ring==0 ? tiles[c.tile].flags0     [c.index] : tiles[c.tile].flags1     [c.index]; };
  const auto is_nodata = [&](const Cell &c){ return (flags(c) & Summary::NO_DATA)!=0; };

  //Call `f(cell, x, y)` for each cell of a tile's rings
  const auto for_rings = [&](const size_t t, const auto f){
    uint32_t i = 0;
    tiles[t].size.for_perimeter([&](const int x, const int y){ f(Cell{t, 0, i++}, x, y); });
    i = 0;
    tiles[t].inner().for_perimeter([&](const int x, const int y){ f(Cell{t, 1, i++}, x+1, y+1); });
  };

  //Regions are also numbered by tile
  struct Region {
    size_t   tile;
    const RegionDistances *distances;
    uint64_t first_block; ///< Blocks of all of the regions are numbered, too
  };
  std::vector<Region>   regions;
  std::vector<uint64_t> first_region;
  std::vector<uint32_t> region_of_block;
  for(size_t t=0;t<tiles.size();t++){
    first_region.push_back(regions.size());
    for(const auto &distances: tiles[t].regions){
      const auto blocks = flat_resolution_detail::RegionSearch(distances.dist).block_count();
      regions.push_back({t, &distances, region_of_block.size()});
      region_of_block.insert(region_of_block.end(), blocks, regions.size()-1);
    }
  }

  //We can see neighbouring tiles, so we know which cells of ring 0 are in flats
  std::vector<uint8_t> flat(count);
  //These are for ring 1. Subtract count0 from a cell's number.
  std::vector<int64_t> region  (count-count0, -1); //Region the cell is in
  std::vector<int32_t> terminal(count-count0, -1); //Which of the region's terminals it is
  #pragma omp parallel for schedule(dynamic)
  for(size_t t=0;t<tiles.size();t++){
    for_rings(t, [&](const Cell &c, const int x, const int y){
      bool is_flat = flags(c)==0 && elevation(c)==elevation(c); //False for NaN
      for(int n=1;n<=8 && is_flat && c.ring==0;n++){
        const auto nc = locate(t, x+d8x[n], y+d8y[n]);
        //Water leaves via the edge of the DEM
        is_flat = nc && !is_nodata(*nc) && !(elevation(*nc)<elevation(c));
      }
      flat[id(c)] = is_flat;
    });
    for(size_t r=0;r<tiles[t].regions.size();r++)
    for(size_t j=0;j<tiles[t].regions[r].terminals.size();j++){
      const auto i = first1[t]-count0+tiles[t].regions[r].terminals[j];
      region  [i]  = first_region[t]+r;
      terminal[i]  = j;
    }
  }

  struct Field {
    std::vector<int64_t> values; //For ring 0
    std::vector<flat_resolution_detail::RegionSearch> regions; //For the flats of ring 1
  };
  Field towards, away;
  for(auto *field: {&towards, &away}){
    field->values.assign(count0, FLAT_UNREACHED);
    field->regions.reserve(regions.size());
    for(const auto &r: regions)
      field->regions.emplace_back(r.distances->dist);
  }

  #pragma omp parallel for schedule(dynamic)
  for(size_t t=0;t<tiles.size();t++)
    for_rings(t, [&](const Cell &c, const int x, const int y){
      const auto i = id(c);
      if(is_nodata(c) || (c.ring==1 && !flat[i])){
        return;
      }

      //Value of `towards` due to neighbours, and of `away`
      auto t_value = FLAT_UNREACHED;
      auto a_value = FLAT_UNREACHED;
      for(int n=1;n<=8;n++){
        const auto nc = locate(t, x+d8x[n], y+d8y[n]);
        if(!nc || is_nodata(*nc)){
          continue;
        }
        if(elevation(*nc)==elevation(c)){
          if(flat[i]!=flat[id(*nc)]){
            t_value = flat[i] ? 2 : 1; //This is next to a low edge, or is one
          }
        } else if(flat[i] && elevation(*nc)>elevation(c)){
          a_value = 1;
        }
      }

      if(c.ring==0){
        towards.values[i] = t_value;
        away.values   [i] = a_value;
      } else {
        const auto r = region  [i-count0];
        const auto j = terminal[i-count0];
        //Values from the summary come from inside of the region
        towards.regions[r].initialize(j, tiles[t].towards1[c.index], false);
        towards.regions[r].initialize(j, t_value,                    true);
        away.regions   [r].initialize(j, tiles[t].away1[c.index],    false);
      }
    });

  //Dijkstra's algorithm. The queue has cells of ring 0, which are represented by their
  //numbers, and blocks of the regions of ring 1, which are represented by count0 plus theirs.
  const auto solve = [&](Field &field){
    radix_heap::pair_radix_heap<uint64_t, uint64_t> queue;
    for(uint64_t i=0;i<count0;i++)
      if(flat[i] && field.values[i]!=FLAT_UNREACHED){
        queue.push(field.values[i], i);
      }
    for(uint64_t b=0;b<region_of_block.size();b++){
      const auto r = region_of_block[b];
      const auto d = field.regions[r].queued(b-regions[r].first_block);
      if(d!=FLAT_UNREACHED){
        queue.push(d, count0+b);
      }
    }

    //Take single steps from a cell whose value is `d`. Those between cells of ring 1 are
    //excursions.
    const auto step = [&](const size_t t, const int ring, const int x, const int y, const int64_t d){
      for(int n=1;n<=8;n++){
        const auto nc = locate(t, x+d8x[n], y+d8y[n]);
        if(!nc || (ring==1 && nc->ring==1)){
          continue;
        }
        const auto ni = id(*nc);
        if(!flat[ni]){
          continue;
        }
        if(nc->ring==0){
          if(d+1<field.values[ni]){
            field.values[ni] = d+1;
            queue.push(d+1, ni);
          }
        } else {
          const auto r = region  [ni-count0];
          const auto j = terminal[ni-count0];
          if(field.regions[r].enter(j, d+1)){
            queue.push(d+1, count0+regions[r].first_block+field.regions[r].block_of(j));
          }
        }
      }
    };

    std::vector<int> finished;
    while(!queue.empty()){
      const int64_t  d = queue.top_key();
      const uint64_t i = queue.top_value();
      queue.pop();

      if(i<count0){
        if(d==field.values[i]){
          const size_t t    = std::upper_bound(first0.begin(), first0.end(), i)-first0.begin()-1;
          const auto [x, y] = tiles[t].size.coordinates(i-first0[t]);
          step(t, 0, x, y, d);
        }
        continue;
      }

      const auto  r      = region_of_block[i-count0];
      const auto &region = regions[r];
      const int   b      = i-count0-region.first_block;
      auto       &search = field.regions[r];
      if(d!=search.queued(b)){
        continue;
      }
      search.take(b, d, finished);
      if(search.queued(b)!=FLAT_UNREACHED){
        queue.push(search.queued(b), i);
      }
      for(const auto j: finished){
        const auto [x, y] = tiles[region.tile].inner().coordinates(region.distances->terminals[j]);
        step(region.tile, 1, x+1, y+1, d);
        search.expand(j, [&](const int block, const int64_t value){
          queue.push(value, count0+region.first_block+block);
        });
      }
    }
  };

  #pragma omp parallel sections
  {
    #pragma omp section
    solve(towards);
    #pragma omp section
    solve(away);
  }

  std::vector<FlatSolution<T>> ret(tiles.size());
  #pragma omp parallel for schedule(dynamic)
  for(size_t t=0;t<tiles.size();t++){
    const auto &size = tiles[t].size;
    if(size.empty()){
      continue;
    }
    auto &sol = ret[t];
    sol.size  = size;

    if(t%grid_width==0){
      sol.dem_edges |= GRID_LEFT;
    }
    if(t%grid_width==static_cast<size_t>(grid_width)-1){
      sol.dem_edges |= GRID_RIGHT;
    }
    if(t<static_cast<size_t>(grid_width)){
      sol.dem_edges |= GRID_TOP;
    }
    if(t+grid_width>=tiles.size()){
      sol.dem_edges |= GRID_BOTTOM;
    }

    const auto begin = static_cast<std::ptrdiff_t>(first0[t]);
    const auto end   = begin+size.perimeter();
    sol.towards.assign(towards.values.begin()+begin, towards.values.begin()+end);
    sol.away   .assign(away   .values.begin()+begin, away   .values.begin()+end);

    TileSize{size.width+2, size.height+2}.for_perimeter([&](const int x, const int y){
      const auto c      = layout.outside(t, x-1, y-1);
      const Cell cell   = c ? Cell{c->tile, 0, tiles[c->tile].size.index(c->x, c->y)} : Cell{};
      const bool exists = c && !is_nodata(cell);
      sol.halo_is_nodata .push_back(!exists);
      sol.halo_elevations.push_back(exists ? elevation(cell)          : T());
      sol.halo_towards   .push_back(exists ? towards.values[id(cell)] : FLAT_UNREACHED);
      sol.halo_away      .push_back(exists ? away.values   [id(cell)] : FLAT_UNREACHED);
    });
  }

  return ret;
}

/**
  @brief Find the flow directions of a tile

  @param[in]  dem       Elevations of the tile, as given to summarize_flats()
  @param[in]  solution  This tile's solution from solve_flats()
  @param[out] flowdirs  D8 flow directions. `FLOWDIR_NO_DATA` where there is no data.
                        Cells of flats which can't be drained are marked NO_FLOW.
*/
template<class T>
void finish_flats(const Array2D<T> &dem, const FlatSolution<T> &solution, Array2D<uint8_t> &flowdirs){
  const int      width  = dem.width();
  const int      height = dem.height();
  const TileSize size{width, height};

  if(solution.size.width!=width || solution.size.height!=height){
    throw std::invalid_argument("The solution is for a tile with different dimensions!");
  }

  //These grids include the halo
  const TileSize padded{width+2, height+2};
  const auto index = [&](const int64_t x, const int64_t y){ return (y+1)*padded.width+(x+1); };
  const int64_t cells = index(-1,height+1);

  std::vector<T>       elevations(cells);
  std::vector<uint8_t> is_nodata (cells);
  std::vector<uint8_t> flat      (cells, false); //Never true in the halo
  std::vector<int64_t> towards   (cells, FLAT_UNREACHED);
  std::vector<int64_t> away      (cells, FLAT_UNREACHED);

  padded.for_perimeter([&](const int x, const int y){
    const auto i = index(x-1,y-1);
    const auto j = padded.index(x,y);
    elevations[i] = solution.halo_elevations.at(j);
    is_nodata [i] = solution.halo_is_nodata .at(j);
    towards   [i] = solution.halo_towards   .at(j);
    away      [i] = solution.halo_away      .at(j);
  });
  for(int y=0;y<height;y++)
  for(int x=0;x<width;x++){
    elevations[index(x,y)] = dem(x,y);
    is_nodata [index(x,y)] = dem.is_no_data(x,y);
  }

  //Direction of a cell which isn't on the edge of the DEM. Neighbours can be in other
  //tiles, so this can't use no_data_neighbour() and steepest_neighbour(), but it's the same.
  const auto gradient_direction = [&](const int x, const int y) -> int {
    for(const int n: {1,3,5,7,2,4,6,8})
      if(is_nodata[index(x+d8x[n],y+d8y[n])]){
        return n;
      }
    const T e = elevations[index(x,y)];
    int    steepest_n     = NO_FLOW;
    double steepest_slope = 0;
    for(int n=1;n<=8;n++){
      const T ne = elevations[index(x+d8x[n],y+d8y[n])];
      if(!(ne<e)){
        continue;
      }
      const double slope = elevation_drop(e,ne)/d8r[n];
      if(steepest_n==NO_FLOW || slope>steepest_slope){
        steepest_n     = n;
        steepest_slope = slope;
      }
    }
    return steepest_n;
  };

  flowdirs.resize(width, height);
  flowdirs.set_no_data(FLOWDIR_NO_DATA);

  for(int y=0;y<height;y++)
  for(int x=0;x<width;x++){
    if(is_nodata[index(x,y)]){
      flowdirs(x,y) = FLOWDIR_NO_DATA;
      continue;
    }

    //The edges of the DEM flow outwards
    const bool left   = x==0        && (solution.dem_edges & GRID_LEFT);
    const bool right  = x==width-1  && (solution.dem_edges & GRID_RIGHT);
    const bool top    = y==0        && (solution.dem_edges & GRID_TOP);
    const bool bottom = y==height-1 && (solution.dem_edges & GRID_BOTTOM);
    if(left){
      flowdirs(x,y) = top ? 2 : (bottom ? 8 : D8_WEST);
    } else if(right){
      flowdirs(x,y) = top ? 4 : (bottom ? 6 : D8_EAST);
    } else if(top){
      flowdirs(x,y) = D8_NORTH;
    } else if(bottom){
      flowdirs(x,y) = D8_SOUTH;
    } else {
      flowdirs(x,y)    = gradient_direction(x,y);
      flat[index(x,y)] = flowdirs(x,y)==NO_FLOW && dem(x,y)==dem(x,y); //False for NaN
    }
  }

  //Gather the cells whose distances are known
  std::vector<int64_t> low, high;
  for(int y=0;y<height;y++)
  for(int x=0;x<width;x++){
    const auto i = index(x,y);
    if(is_nodata[i]){
      continue;
    }
    if(size.on_perimeter(x,y)){
      towards[i] = solution.towards[size.index(x,y)];
      away   [i] = solution.away   [size.index(x,y)];
    } else {
      for(int n=1;n<=8;n++){
        const auto ni = index(x+d8x[n],y+d8y[n]);
        if(is_nodata[ni]){
          continue;
        }
        if(elevations[ni]==elevations[i] && flat[ni]!=flat[i]){
          towards[i] = flat[i] ? 2 : 1;
        } else if(flat[i] && elevations[ni]>elevations[i]){
          away[i] = 1;
        }
      }
    }
    if(flat[i] && towards[i]!=FLAT_UNREACHED){
      low.push_back(i);
    }
    if(flat[i] && away[i]!=FLAT_UNREACHED){
      high.push_back(i);
    }
  }

  flat_resolution_detail::spread_distances(padded.width, flat, std::move(low),  towards);
  flat_resolution_detail::spread_distances(padded.width, flat, std::move(high), away);

  //Low edges are lower than all of a flat's cells. Either all of the cells of a flat that
  //are connected to each other have a value for `away`, or none do.
  const auto height_in_flat = [&](const int64_t i){
    if(towards[i]==1){
      return std::numeric_limits<int64_t>::min();
    }
    return 2*towards[i]-(away[i]==FLAT_UNREACHED ? 0 : away[i]);
  };

  for(int y=0;y<height;y++)
  for(int x=0;x<width;x++){
    const auto i = index(x,y);
    if(!flat[i] || towards[i]==FLAT_UNREACHED){
      continue;
    }
    auto lowest = height_in_flat(i);
    int flowdir = NO_FLOW;
    for(int n=1;n<=8;n++){
      const auto ni = index(x+d8x[n],y+d8y[n]);
      if(is_nodata[ni] || elevations[ni]!=elevations[i]){
        continue;
      }
      //Prefer cardinal neighbours to diagonal ones
      const auto nh     = height_in_flat(ni);
      const bool closer = nh==lowest && flowdir!=NO_FLOW && n8_diag[flowdir] && !n8_diag[n];
      if(nh<lowest || closer){
        lowest  = nh;
        flowdir = n;
      }
    }
    flowdirs(x,y) = flowdir;
  }
}

}
