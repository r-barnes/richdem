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

  For a tile with N cells, P of which are on its perimeter, finish_flats() takes
  O(N + P log P) time.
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
#include <bit>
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

/**
  @brief Everything that needs to be known about a tile to resolve flats in other tiles

  Process 0 needs to hold the summaries of all of the tiles. Therefore, distances are only
  stored for cells which are in flats, and there aren't separate allocations for each region.
*/
template<class T>
struct FlatSummary {
  static constexpr uint8_t NO_DATA = 1; ///< The cell is NoData
  static constexpr uint8_t DRAINS  = 2; ///< The cell has a lower or NoData neighbour in the tile

  ///As FLAT_UNREACHED, but for distances within a tile
  static constexpr int32_t UNREACHED = std::numeric_limits<int32_t>::max();

  TileSize size;

  //These have one element for each cell of a ring; see TileSize
  std::vector<T>       elevations0; ///< Of ring 0
  std::vector<uint8_t> flags0;
  std::vector<T>       elevations1; ///< Of ring 1
  std::vector<uint8_t> flags1;

  //The cells of ring 1 which are in flats are called terminals. They're grouped by region:
  //cells which are connected by paths inside of ring 0. These have an element for each.
  std::vector<uint32_t> terminals;  ///< Index within ring 1
  std::vector<int32_t>  towards;    ///< Considering only cells inside of ring 0
  std::vector<int32_t>  away;       ///< Considering only paths inside of ring 0

  std::vector<uint32_t> region_start = {0}; ///< First terminal of each region, and then the total

  //The regions' matrices of distances between their terminals; see CompactDistanceMatrix.
  //The entries for terminal `i` are entries[row_start[i],row_start[i+1])
  std::vector<uint32_t> row_start = {0};
  std::vector<CompactDistanceMatrix::Entry> entries;

  ///Dimensions of the part of the tile whose perimeter is ring 1
  TileSize inner() const {
    return (size.width>2 && size.height>2) ? TileSize{size.width-2, size.height-2} : TileSize{};
  }

  template<class Archive>
  void serialize(Archive &ar){
    ar(size, elevations0, flags0, elevations1, flags1, terminals, towards, away, region_start, row_start, entries);
  }
};

///What a tile needs to know about the others to resolve its flats
template<class T>
struct FlatSolution {
  static constexpr uint8_t NO_DATA = 1; ///< The cell is NoData, or there isn't a cell
  static constexpr uint8_t FLAT    = 2; ///< The cell is in a flat

  TileSize size;                    ///< Dimensions of the tile
  uint8_t dem_edges = 0;            ///< Sides of the tile which are edges of the DEM: GRID_LEFT, &c

  //Of the cells of the tile's perimeter which are in flats, in order. The tile can find out
  //which these are using the halo.
  std::vector<int64_t> towards;
  std::vector<int64_t> away;

  //The halo is the cells of other tiles which surround this one. It's the perimeter of a
  //tile which is larger by one cell on each side.
  std::vector<T>       halo_elevations;
  std::vector<uint8_t> halo_flags;
  std::vector<int64_t> halo_towards; ///< Of the halo's cells which are in flats, in order
  std::vector<int64_t> halo_away;

  template<class Archive>
  void serialize(Archive &ar){
    ar(size, dem_edges, towards, away, halo_elevations, halo_flags, halo_towards, halo_away);
  }
};

namespace flat_resolution_detail {

/**
  @brief Breadth-first search from many cells, each of which has its own initial value

  @param[in]     stride  Width of the grid
  @param[in]     flat    Cells which may be entered. None can be on the edge of the grid.
  @param[in]     seeds   Cells to start from, in order of increasing value
  @param[in,out] values  Initial values of the seeds; FLAT_UNREACHED elsewhere in the flats
*/
inline void spread_distances(
  const int64_t               stride,
  const std::vector<uint8_t> &flat,
  const std::vector<int64_t> &seeds,
  std::vector<int64_t>       &values
){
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

///Add to a count which is used to number things with 32 bits
inline uint32_t checked_add(const uint32_t count, const uint64_t more){
  if(more>std::numeric_limits<uint32_t>::max()-count){
    throw std::overflow_error("There are too many flats to resolve! Use larger tiles.");
  }
  return count+static_cast<uint32_t>(more);
}

///A subset of the numbers less than some limit. The subset's members are also numbered.
class Subset {
 private:
  std::vector<uint64_t> bits;
  std::vector<uint32_t> before; ///< Number of members before each element of `bits`
  uint32_t count = 0;

 public:
  ///`is_member(i)` is called once for each number less than `limit`, in order
  template<class F>
  void assign(const uint32_t limit, const F is_member){
    bits  .assign((static_cast<uint64_t>(limit)+63)/64, 0);
    before.assign(bits.size(), 0);
    count = 0;
    for(uint32_t i=0;i<limit;i++){
      if(i%64==0){
        before[i/64] = count;
      }
      if(is_member(i)){
        bits[i/64] |= uint64_t(1)<<(i%64);
        count++;
      }
    }
  }

  uint32_t size() const { return count; }

  bool contains(const uint32_t i) const { return (bits[i/64]>>(i%64))&1; }

  ///Number of members which are less than `i`
  uint32_t rank(const uint32_t i) const {
    return before[i/64]+std::popcount(bits[i/64]&((uint64_t(1)<<(i%64))-1));
  }

  ///The member whose rank is `r`
  uint32_t member(const uint32_t r) const {
    const auto w = std::upper_bound(before.begin(), before.end(), r)-before.begin()-1;
    auto word    = bits[w];
    for(auto k=r-before[w];k>0;k--)
      word &= word-1; //Clear the lowest set bit
    return w*64+std::countr_zero(word);
  }
};

/**
  @brief The terminals of all of the regions during a search using Dijkstra's algorithm

  When a path enters a region at terminal `i`, we need to compare the current value of
  every terminal `j` to that of `i` plus the distance `D(i,j)`. Three things make this fast:

    * Paths usually enter a region near to where the last one did. We hold the row of `D`
      that was used last and update it using only the entries between it and the next one.
    * Terminals are divided into blocks. For each, we know the least distance in the current
      row and the greatest value of a terminal, so we can skip blocks which can't improve.
    * A terminal's value may improve many times before it's final. So, only the best terminal
      of each block is in the queue.

  Regions, terminals, and blocks are all numbered consecutively, in the order that the
  regions are added.
*/
class RegionSearch {
 private:
  static constexpr int     BLOCK = 32;
  static constexpr int32_t STALE = std::numeric_limits<int32_t>::min();

  struct Region {
    const uint32_t *row_start;                   ///< See FlatSummary
    const CompactDistanceMatrix::Entry *entries;
    uint64_t first_terminal;
    uint64_t first_block;
    int32_t  row = -1;                           ///< Row which `steps` describes; -1 is all zeros
  };

  struct Block {
    int64_t highest = FLAT_UNREACHED; ///< No key in the block is greater than this
    int64_t queued  = FLAT_UNREACHED; ///< Least value which isn't final. The queue has this.
    int32_t sum     = 0;              ///< Of the block's part of `steps`
    int32_t lowest  = STALE;          ///< Least partial sum of the block's part of `steps`
  };

  std::vector<Region>   regions;
  std::vector<Block>    blocks;
  std::vector<uint32_t> region_of_block;
  std::vector<int32_t>  steps;        ///< Differences between successive elements of the row
  //Twice the terminal's value, plus one if the value came from outside of the region. If it
  //came from within, then the values of the other terminals already account for it.
  std::vector<int64_t>  keys;

  uint64_t end_of_block(const uint64_t b) const {
    const auto r = region_of_block[b];
    return std::min(terminals_end(r), regions[r].first_terminal+(b-regions[r].first_block+1)*BLOCK);
  }
  uint64_t start_of_block(const uint64_t b) const {
    const auto &region = regions[region_of_block[b]];
    return region.first_terminal+(b-region.first_block)*BLOCK;
  }
  uint64_t terminals_end(const uint32_t r) const { return r+1<regions.size() ? regions[r+1].first_terminal : keys.size(); }
  uint64_t blocks_end   (const uint32_t r) const { return r+1<regions.size() ? regions[r+1].first_block    : blocks.size(); }

  uint64_t block_of(const uint32_t r, const uint64_t terminal) const {
    return regions[r].first_block+(terminal-regions[r].first_terminal)/BLOCK;
  }

  void change_steps(const Region &region, const int32_t row, const int sign){
    for(auto e=region.row_start[row];e<region.row_start[row+1];e++){
      const auto &entry = region.entries[e];
      steps[region.first_terminal+entry.col] += sign*entry.val;
      blocks[region.first_block+entry.col/BLOCK].lowest = STALE;
    }
  }

  void go_to_row(Region &region, const int32_t row){
    while(region.row<row)
      change_steps(region, ++region.row, 1);
    while(region.row>row)
      change_steps(region, region.row--, -1);
  }

 public:
  ///Make space for this many regions and terminals
  void reserve(const uint64_t region_count, const uint64_t terminal_count){
    regions.reserve(region_count);
    steps  .reserve(terminal_count);
    keys   .reserve(terminal_count);
  }

  ///The summary must outlive this
  template<class T>
  void add_regions(const FlatSummary<T> &summary){
    for(size_t r=0;r+1<summary.region_start.size();r++){
      const auto start = summary.region_start[r];
      const auto count = summary.region_start[r+1]-start;
      regions.push_back({summary.row_start.data()+start, summary.entries.data(), keys.size(), blocks.size()});
      steps.resize(steps.size()+count, 0);
      keys .resize(keys .size()+count, FLAT_UNREACHED);
      blocks         .resize(blocks.size()+(count+BLOCK-1)/BLOCK);
      region_of_block.resize(blocks.size(), regions.size()-1);
    }
  }

  uint64_t block_count() const { return blocks.size(); }
  uint32_t region_of(const uint64_t block) const { return region_of_block[block]; }

  int64_t value(const uint64_t terminal) const {
    return keys[terminal]==FLAT_UNREACHED ? FLAT_UNREACHED : keys[terminal]/2;
  }

  ///Offer a terminal a value before the search begins
  void initialize(const uint32_t region, const uint64_t terminal, const int64_t value, const bool from_outside){
    if(value<this->value(terminal)){
      keys[terminal] = 2*value+from_outside;
      auto &queued   = blocks[block_of(region,terminal)].queued;
      queued         = std::min(queued, value);
    }
  }

  ///The value for which a block is in the queue, or FLAT_UNREACHED
  int64_t queued(const uint64_t block) const { return blocks[block].queued; }

  ///Offer a terminal a value from outside of its region. Calls `add_to_queue(block, value)`
  ///if the terminal's block needs to be added to the queue.
  template<class F>
  void enter(const uint32_t region, const uint64_t terminal, const int64_t value, const F add_to_queue){
    if(value>=this->value(terminal)){
      return;
    }
    keys[terminal] = 2*value+1;
    const auto b   = block_of(region,terminal);
    if(value<blocks[b].queued){
      blocks[b].queued = value;
      add_to_queue(b, value);
    }
  }

  ///Find the terminals of a block whose value is `d`, which is now final. Afterwards, the
  ///block needs to be added to the queue again unless queued() is FLAT_UNREACHED.
  void take(const uint64_t block, const int64_t d, std::vector<uint64_t> &terminals){
    terminals.clear();
    auto &queued = blocks[block].queued;
    queued       = FLAT_UNREACHED;
    for(auto j=start_of_block(block);j<end_of_block(block);j++){
      const auto v = value(j);
      if(v==d){
        terminals.push_back(j);
      } else if(v>d){
        queued = std::min(queued, v);
      }
    }
  }

  ///Offer values to a region's other terminals using paths from `terminal` within the
  ///region. Calls `add_to_queue(block, value)` for blocks which need to be added to the queue.
  template<class F>
  void expand(const uint32_t r, const uint64_t terminal, const F add_to_queue){
    if(keys[terminal]%2==0){
      return;
    }
    auto &region = regions[r];
    go_to_row(region, terminal-region.first_terminal);

    auto       before = value(terminal); //Value offered to the last terminal of the previous block
    auto       start  = region.first_terminal;
    const auto last   = terminals_end(r);
    for(auto b=region.first_block;b<blocks_end(r);b++){
      auto      &block = blocks[b];
      const auto end   = std::min(last, start+BLOCK);
      if(block.lowest==STALE){
        block.sum    = 0;
        block.lowest = std::numeric_limits<int32_t>::max();
        for(auto j=start;j<end;j++){
          block.sum   += steps[j];
          block.lowest = std::min(block.lowest, block.sum);
        }
      }

      if(2*(before+block.lowest)<block.highest){
        auto offer    = before;
        auto best     = block.queued;
        block.highest = 0;
        for(auto j=start;j<end;j++){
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
      start   = end;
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

  //Within each of these, the seeds all have the same value
  flat_resolution_detail::spread_distances(width, flat, low,  towards);
  flat_resolution_detail::spread_distances(width, flat, high, away);

  inner.for_perimeter([&](const int x, const int y){
    ret.elevations1.push_back(dem(x+1,y+1));
    ret.flags1     .push_back(flags(x+1,y+1));
  });

  //Finding the distances needs a lot of memory, so don't hold on to more than we need
  const auto of_ring = [&](std::vector<int64_t> &values){
    std::vector<int32_t> of_cells;
    inner.for_perimeter([&](const int x, const int y){
      const auto v = values[index(x+1,y+1)];
      of_cells.push_back(v==FLAT_UNREACHED ? Summary::UNREACHED : v);
    });
    std::vector<int64_t>().swap(values);
    return of_cells;
  };
  const auto towards1 = of_ring(towards);
  const auto away1    = of_ring(away);
  flags.clear();

  for(const auto &region: boundary_distances(inner, [&](const int x, const int y){ return flat[index(x+1,y+1)]!=0; })){
    const auto entries_before = ret.entries.size();
    for(size_t i=0;i<region.terminals.size();i++){
      const auto cell = region.terminals[i];
      ret.terminals.push_back(cell);
      ret.towards  .push_back(towards1[cell]);
      ret.away     .push_back(away1[cell]);
      ret.row_start.push_back(entries_before+region.dist.row_end[i]);
    }
    ret.entries.insert(ret.entries.end(), region.dist.entries.begin(), region.dist.entries.end());
    ret.region_start.push_back(ret.terminals.size());
  }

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

  const auto elevation = [&](const Cell &c){ return c.ring==0 ? tiles[c.tile].elevations0[c.index] : tiles[c.tile].elevations1[c.index]; };
  const auto flags     = [&](const Cell &c){ return c.ring==0 ? tiles[c.tile].flags0     [c.index] : tiles[c.tile].flags1     [c.index]; };
  const auto is_nodata = [&](const Cell &c){ return (flags(c) & Summary::NO_DATA)!=0; };

  //We can see neighbouring tiles, so we know which cells of ring 0 are in flats. Those of
  //each ring are numbered consecutively by tile.
  using flat_resolution_detail::Subset;
  std::vector<Subset> flats0(tiles.size()), flats1(tiles.size());
  #pragma omp parallel for schedule(dynamic)
  for(size_t t=0;t<tiles.size();t++){
    const auto &tile = tiles[t];
    flats0[t].assign(tile.size.perimeter(), [&](const uint32_t i){
      const Cell c{t, 0, i};
      if(flags(c)!=0 || elevation(c)!=elevation(c)){ //The latter is true for NaN
        return false;
      }
      const auto [x, y] = tile.size.coordinates(i);
      for(int n=1;n<=8;n++){
        const auto nc = locate(t, x+d8x[n], y+d8y[n]);
        //Water leaves via the edge of the DEM
        if(!nc || is_nodata(*nc) || elevation(*nc)<elevation(c)){
          return false;
        }
      }
      return true;
    });
    flats1[t].assign(tile.inner().perimeter(), [&](const uint32_t i){
      const Cell c{t, 1, i};
      return flags(c)==0 && elevation(c)==elevation(c);
    });
  }
  std::vector<uint64_t> first0 = {0}, first1 = {0};
  std::vector<uint32_t> first_region = {0};
  for(size_t t=0;t<tiles.size();t++){
    first0.push_back(first0.back()+flats0[t].size());
    first1.push_back(first1.back()+flats1[t].size());
    first_region.push_back(flat_resolution_detail::checked_add(first_region.back(), tiles[t].region_start.size()-1));
  }
  const auto is_flat = [&](const Cell &c){ return (c.ring==0 ? flats0 : flats1)[c.tile].contains(c.index); };
  const auto number0 = [&](const Cell &c){ return first0[c.tile]+flats0[c.tile].rank(c.index); };
  const auto tile_of = [](const auto &first, const uint64_t i){ return std::upper_bound(first.begin(), first.end(), i)-first.begin()-1; };

  //All of the flat cells of ring 1 are terminals, but terminals are ordered by region
  struct Terminal {
    uint32_t region; //Within all of the tiles
    uint32_t index;  //Within the tile
  };
  std::vector<Terminal> terminals(first1.back());
  #pragma omp parallel for schedule(dynamic)
  for(size_t t=0;t<tiles.size();t++){
    const auto &tile = tiles[t];
    for(size_t r=0;r+1<tile.region_start.size();r++)
    for(auto j=tile.region_start[r];j<tile.region_start[r+1];j++)
      terminals[first1[t]+flats1[t].rank(tile.terminals[j])] = {static_cast<uint32_t>(first_region[t]+r), j};
  }

  //Uses Dijkstra's algorithm to find `towards` or `away` for the flat cells of ring 0. The
  //queue has the numbers of these, and also of blocks of terminals plus the former's count.
  const auto solve = [&](const bool is_towards){
    std::vector<int64_t> values(first0.back(), FLAT_UNREACHED);
    flat_resolution_detail::RegionSearch search;
    search.reserve(first_region.back(), first1.back());
    for(const auto &tile: tiles)
      search.add_regions(tile);

    //Find flat cells which are next to their edges
    for(size_t t=0;t<tiles.size();t++){
      const auto &tile = tiles[t];
      const auto next_to_edge = [&](const Cell &c, const int x, const int y){
        for(int n=1;n<=8;n++){
          const auto nc = locate(t, x+d8x[n], y+d8y[n]);
          if(!nc || is_nodata(*nc)){
            continue;
          }
          if(is_towards ? (elevation(*nc)==elevation(c) && !is_flat(*nc)) : elevation(*nc)>elevation(c)){
            return true;
          }
        }
        return false;
      };
      for(uint32_t k=0;k<flats0[t].size();k++){
        const Cell c{t, 0, flats0[t].member(k)};
        const auto [x, y] = tile.size.coordinates(c.index);
        if(next_to_edge(c, x, y)){
          values[first0[t]+k] = is_towards ? 2 : 1; //The low edge itself is 1
        }
      }
      for(size_t r=0;r+1<tile.region_start.size();r++)
      for(auto j=tile.region_start[r];j<tile.region_start[r+1];j++){
        const auto region = first_region[t]+r;
        const auto inside = (is_towards ? tile.towards : tile.away)[j];
        if(inside!=Summary::UNREACHED){
          search.initialize(region, first1[t]+j, inside, false);
        }
        //The summary already has all of the cells with higher neighbours
        const Cell c{t, 1, tile.terminals[j]};
        const auto [x, y] = tile.inner().coordinates(c.index);
        if(is_towards && next_to_edge(c, x+1, y+1)){
          search.initialize(region, first1[t]+j, 2, true);
        }
      }
    }

    radix_heap::pair_radix_heap<uint64_t, uint64_t> queue;
    const auto add_block = [&](const uint64_t block, const int64_t value){ queue.push(value, values.size()+block); };
    for(uint64_t i=0;i<values.size();i++)
      if(values[i]!=FLAT_UNREACHED){
        queue.push(values[i], i);
      }
    for(uint64_t b=0;b<search.block_count();b++)
      if(search.queued(b)!=FLAT_UNREACHED){
        add_block(b, search.queued(b));
      }

    //Take single steps from a cell whose value is `d`. Those between cells of ring 1 are
    //excursions.
    const auto step = [&](const size_t t, const int ring, const int x, const int y, const int64_t d){
      for(int n=1;n<=8;n++){
        const auto nc = locate(t, x+d8x[n], y+d8y[n]);
        if(!nc || (ring==1 && nc->ring==1) || !is_flat(*nc)){
          continue;
        }
        if(nc->ring==0){
          const auto i = number0(*nc);
          if(d+1<values[i]){
            values[i] = d+1;
            queue.push(d+1, i);
          }
        } else {
          const auto &terminal = terminals[first1[t]+flats1[t].rank(nc->index)];
          search.enter(terminal.region, first1[t]+terminal.index, d+1, add_block);
        }
      }
    };

    std::vector<uint64_t> finished;
    while(!queue.empty()){
      const int64_t  d = queue.top_key();
      const uint64_t i = queue.top_value();
      queue.pop();

      if(i<values.size()){
        if(d==values[i]){
          const size_t t    = tile_of(first0, i);
          const auto [x, y] = tiles[t].size.coordinates(flats0[t].member(i-first0[t]));
          step(t, 0, x, y, d);
        }
        continue;
      }

      const auto block = i-values.size();
      if(d!=search.queued(block)){
        continue;
      }
      search.take(block, d, finished);
      if(search.queued(block)!=FLAT_UNREACHED){
        add_block(block, search.queued(block));
      }
      const auto   region = search.region_of(block);
      const size_t t      = tile_of(first_region, region);
      for(const auto j: finished){
        const auto [x, y] = tiles[t].inner().coordinates(tiles[t].terminals[j-first1[t]]);
        step(t, 1, x+1, y+1, d);
        search.expand(region, j, add_block);
      }
    }
    return values;
  };

  //One at a time, since this needs a lot of memory
  const auto towards = solve(true);
  const auto away    = solve(false);
  std::vector<Terminal>().swap(terminals);

  std::vector<FlatSolution<T>> ret(tiles.size());
  #pragma omp parallel for schedule(dynamic)
  for(size_t t=0;t<tiles.size();t++){
    using Solution = FlatSolution<T>;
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
    const auto end   = static_cast<std::ptrdiff_t>(first0[t+1]);
    sol.towards.assign(towards.begin()+begin, towards.begin()+end);
    sol.away   .assign(away   .begin()+begin, away   .begin()+end);

    const TileSize padded{size.width+2, size.height+2};
    sol.halo_elevations.reserve(padded.perimeter());
    sol.halo_flags     .reserve(padded.perimeter());
    padded.for_perimeter([&](const int x, const int y){
      const auto c = locate(t, x-1, y-1);
      if(!c || is_nodata(*c)){
        sol.halo_elevations.push_back(T());
        sol.halo_flags     .push_back(Solution::NO_DATA);
        return;
      }
      sol.halo_elevations.push_back(elevation(*c));
      sol.halo_flags     .push_back(is_flat(*c) ? Solution::FLAT : 0);
      if(is_flat(*c)){
        sol.halo_towards.push_back(towards[number0(*c)]);
        sol.halo_away   .push_back(away   [number0(*c)]);
      }
    });
    sol.halo_towards.shrink_to_fit();
    sol.halo_away   .shrink_to_fit();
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
  //If a cell isn't in a flat but is next to one at the same elevation, it's a low edge. We
  //don't look at the values of any other cells which aren't in flats.
  std::vector<int64_t> towards   (cells, 1);
  std::vector<int64_t> away      (cells, FLAT_UNREACHED);

  size_t flat_cells = 0;
  padded.for_perimeter([&](const int x, const int y){
    const auto i = index(x-1,y-1);
    const auto j = padded.index(x,y);
    elevations[i] = solution.halo_elevations.at(j);
    is_nodata [i] = (solution.halo_flags.at(j) & FlatSolution<T>::NO_DATA)!=0;
    if(solution.halo_flags[j] & FlatSolution<T>::FLAT){
      towards[i] = solution.halo_towards.at(flat_cells);
      away   [i] = solution.halo_away   .at(flat_cells);
      flat_cells++;
    }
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
  const auto add_known = [&](const int64_t i){
    if(towards[i]!=FLAT_UNREACHED){
      low.push_back(i);
    }
    if(away[i]!=FLAT_UNREACHED){
      high.push_back(i);
    }
  };
  //These all have the least value that a flat's cells can have
  for(int y=1;y<height-1;y++)
  for(int x=1;x<width-1;x++){
    const auto i = index(x,y);
    if(!flat[i]){
      continue;
    }
    towards[i] = FLAT_UNREACHED;
    for(int n=1;n<=8;n++){
      const auto ni = index(x+d8x[n],y+d8y[n]);
      if(elevations[ni]>elevations[i]){
        away[i] = 1;
      } else if(elevations[ni]==elevations[i] && !flat[ni]){
        towards[i] = 2;
      }
    }
    add_known(i);
  }
  //These can have any value
  const auto inner_low  = static_cast<std::ptrdiff_t>(low .size());
  const auto inner_high = static_cast<std::ptrdiff_t>(high.size());
  flat_cells = 0;
  size.for_perimeter([&](const int x, const int y){
    const auto i = index(x,y);
    if(flat[i]){
      towards[i] = solution.towards.at(flat_cells);
      away   [i] = solution.away   .at(flat_cells);
      flat_cells++;
      add_known(i);
    }
  });
  //There can be many more cells inside of the tile than on its perimeter, so sort only these
  std::sort(low .begin()+inner_low,  low .end(), [&](const int64_t a, const int64_t b){ return towards[a]<towards[b]; });
  std::sort(high.begin()+inner_high, high.end(), [&](const int64_t a, const int64_t b){ return away   [a]<away   [b]; });

  flat_resolution_detail::spread_distances(padded.width, flat, low,  towards);
  flat_resolution_detail::spread_distances(padded.width, flat, high, away);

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
