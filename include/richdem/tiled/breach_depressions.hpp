/**
  @file
  @brief Depression-breaching with limits for DEMs which are divided into tiles

  Each depression is drained by a channel which starts at its lowest point, its pit, and
  follows the drainage tree (see drainage_tree.hpp). Say that we'd like to lower the
  water in the depression to some level. The channel begins at the first cell which is
  above this level, lowers that cell and the ones after it to the level, and ends upon
  reaching a cell which is already at or below it. The lower the level, the longer and
  deeper the channel.

  We choose the lowest level, no lower than the pit, for which the channel

    * doesn't lower any cell by more than BreachLimits::depth and
    * doesn't lower more than BreachLimits::length cells.

  Without limits, this is complete breaching. If the limits prevent a depression from
  being drained completely, then a shallower depression is left behind. Filling the
  result eliminates it.

  A depression's channel depends only on the original elevations along its path. Where
  channels overlap, the lowest level wins. The result therefore depends neither on the
  order in which depressions are considered nor on how the DEM is divided into tiles.

  The steps are

    1. SummarizeTree(), SolveTree(), and FinishTree() find the drainage tree.
    2. SummarizeChannels() and SolveChannels() find out how far water which leaves each
       tile could be lowered by digging in the tiles beyond.
    3. SummarizeCarving() decides on the channels of each depression and carves the parts
       which are in the same tile. SolveCarving() finds the parts in other tiles.
    4. FinishCarving() carves those.

  Hence, no matter how many tiles a channel crosses, each tile is visited four times and
  its neighbours are consulted three times. BreachDepressionsWithLimits() does all of
  this for a DEM which is in memory.

  The size of the first and last summaries is proportional to a tile's perimeter. So is
  that of the second if the length of channels isn't limited. If it is, there are also up
  to BreachLimits::length values for each place where the drainage tree enters a tile.
*/
#pragma once

#include <richdem/common/Array2D.hpp>
#include <richdem/common/constants.hpp>
#include <richdem/flowmet/elevation_drop.hpp>
#include <richdem/tiled/drainage_tree.hpp>
#include <richdem/tiled/layout.hpp>

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <limits>
#include <queue>
#include <stdexcept>
#include <utility>
#include <vector>

namespace richdem::tiled {

///Limits on the channels made by breaching
struct BreachLimits {
  static constexpr uint32_t UNLIMITED = std::numeric_limits<uint32_t>::max();

  double depth    = std::numeric_limits<double>::infinity(); ///< Greatest amount by which a cell can be lowered
  uint32_t length = UNLIMITED; ///< Greatest number of cells which a depression's channel can lower
  bool partial    = true;      ///< If false, depressions which can't be drained completely are left alone

  void validate() const {
    if(!(depth>=0))
      throw std::invalid_argument("The depth of channels must be limited to a non-negative number!");
  }
};

///A choice of how much to dig: `level` is the lowest that water can be drained to by
///lowering `length` cells
template<class T>
struct Channel {
  uint32_t length = 0;
  T level         = 0;

  template<class Archive>
  void serialize(Archive &ar){ ar(length, level); }
};

///Choices for which each is longer and lower than the previous one. If lengths aren't
///limited, they're all zero, so there's at most one choice.
template<class T>
using Channels = std::vector<Channel<T>>;

///What digging within a tile can do for water which begins at one of its cells
template<class T>
struct Passage {
  static constexpr uint32_t NOWHERE = std::numeric_limits<uint32_t>::max();
  static constexpr T UNDRAINED      = std::numeric_limits<T>::max();

  uint32_t entry = 0;       ///< Cell of the perimeter at which water enters the tile
  uint32_t exit  = NOWHERE; ///< Cell of the perimeter at which it leaves, if this matters

  //For channels which have already begun when they reach this cell, so that it has to be
  //lowered too
  Channels<T> channels;     ///< Those which end within the tile
  bool crosses    = false;  ///< Whether channels can continue into the next tile
  uint32_t length = 0;      ///< How many cells are lowered by those which do
  T floor         = 0;      ///< Lowest that these cells can be made

  //For a pool of water which is at least as high as this cell
  T level     = UNDRAINED;  ///< Lowest level possible using channels which end within the tile
  Channels<T> outflow;      ///< Ways of draining the pool into the next tile
  bool climbs = false;      ///< Whether the pool can also extend into the next tile

  template<class Archive>
  void serialize(Archive &ar){
    ar(entry, exit, channels, crosses, length, floor, level, outflow, climbs);
  }
};

///What digging beyond a tile can do for water which leaves it
template<class T>
struct Beyond {
  uint32_t exit = 0;    ///< Cell of the perimeter at which the water leaves
  T elevation   = 0;    ///< Elevation of the next cell
  Channels<T> channels; ///< Choices for channels which lower the next cell
  T level       = 0;    ///< Lowest level for a pool which extends into the next cell

  template<class Archive>
  void serialize(Archive &ar){ ar(exit, elevation, channels, level); }
};

///What a tile needs to tell the others so that channels can be chosen
template<class T>
struct ChannelSummary {
  TileSize size;
  //One element for each cell of the tile's perimeter; see TileSize
  std::vector<uint8_t> drains;         ///< See tiled::drain
  std::vector<T> elevations;
  std::vector<uint32_t> relieves;      ///< Where the tile is left if RELIEVED is passed on, or NOWHERE
  std::vector<Passage<T>> passages;    ///< One for each place where the tree enters the tile

  template<class Archive>
  void serialize(Archive &ar){ ar(size, drains, elevations, relieves, passages); }
};

///What a tile needs to know about the others to choose channels
template<class T>
struct ChannelSolution {
  std::vector<Beyond<T>> beyond;  ///< One for each place where the tree leaves for another tile
  std::vector<uint32_t> entries;  ///< Cells of the perimeter where the tree enters
  std::vector<uint32_t> relieved; ///< Cells of the perimeter which are RELIEVED by other tiles

  template<class Archive>
  void serialize(Archive &ar){ ar(beyond, entries, relieved); }
};

///What a tile needs to tell the others so that channels can cross tiles
template<class T>
struct CarveSummary {
  ///Indicates that there's no channel
  static constexpr T NONE = std::numeric_limits<T>::max();

  ///How low the cells are between where the tree enters and leaves a tile
  struct Crossing {
    uint32_t entry = 0;
    uint32_t exit  = 0;
    T channel = 0; ///< Channels below this level cross the tile
    T pool    = 0; ///< As above, but for channels which might not have begun yet

    template<class Archive>
    void serialize(Archive &ar){ ar(entry, exit, channel, pool); }
  };

  TileSize size;
  //One element for each cell of the tile's perimeter; see TileSize
  std::vector<uint8_t> drains; ///< See tiled::drain
  std::vector<T> elevations;   ///< After carving
  std::vector<T> channels;     ///< Level of the lowest channel which leaves here, or NONE
  std::vector<T> pools;        ///< As above, but for channels which haven't begun yet
  std::vector<Crossing> crossings;

  template<class Archive>
  void serialize(Archive &ar){ ar(size, drains, elevations, channels, pools, crossings); }
};

///Channels which enter a tile from others. The vectors have one element for each cell of
///the tile's perimeter and are as in CarveSummary.
template<class T>
struct CarveSolution {
  std::vector<T> channels;
  std::vector<T> pools;

  template<class Archive>
  void serialize(Archive &ar){ ar(channels, pools); }
};

namespace detail {

///Add a choice which is at least as long as the others
template<class T>
void AddChannel(Channels<T> &channels, const uint32_t length, const T level){
  if(!channels.empty()){
    if(level>=channels.back().level)
      return;
    if(length==channels.back().length)
      channels.pop_back();
  }
  channels.push_back({length, level});
}

///Extend channels by `length` cells which can't be lowered any further than `floor`
template<class T>
void AddExtended(
  Channels<T> &to, const Channels<T> &channels, const uint32_t length, const T floor, const uint32_t limit
){
  for(const auto &c: channels){
    if(c.length>limit-length)
      break;
    AddChannel(to, c.length+length, std::max(c.level, floor));
  }
}

///Lowest level possible if a channel's two ends are chosen separately
template<class T>
T BestLevel(const Channels<T> &a, const Channels<T> &b, const uint32_t limit){
  T ret  = Passage<T>::UNDRAINED;
  auto j = b.size();
  for(const auto &c: a){
    while(j>0 && b[j-1].length>limit-c.length)
      j--;
    if(j==0)
      break;
    ret = std::min(ret, std::max(c.level, b[j-1].level));
  }
  return ret;
}

///All of the ways of draining water which leaves a cell for another tile
template<class T>
Channels<T> ChannelsBeyond(const Beyond<T> &beyond, const T exit_elevation){
  Channels<T> ret;
  if(beyond.elevation<exit_elevation) //No need to dig any farther
    ret.push_back({0, beyond.elevation});
  AddExtended(ret, beyond.channels, 0, std::numeric_limits<T>::lowest(), BreachLimits::UNLIMITED);
  return ret;
}

///Lowest level for a pool, considering what can be done beyond the tile
template<class T>
T PoolLevel(const Passage<T> &p, const Beyond<T> &beyond, const T exit_elevation, const uint32_t limit){
  T ret = std::min(p.level, BestLevel(p.outflow, ChannelsBeyond(beyond, exit_elevation), limit));
  if(p.climbs)
    ret = std::min(ret, beyond.level);
  return ret;
}

///Explores the drainage tree within a tile
template<class T>
class ChannelFinder {
 public:
  ChannelFinder(const Array2D<T> &dem, const Array2D<uint8_t> &drains, const BreachLimits &limits)
    : dem(dem), drains(drains), limits(limits), offsets(NeighbourOffsets(dem)),
      size{dem.width(), dem.height()}, unit(limits.length==BreachLimits::UNLIMITED ? 0 : 1) {}

  ///The next cell in the same tile, if there is one
  uint32_t next(const uint32_t c) const { return c+offsets[drains(c) & drain::DIRECTION]; }

  bool drainsToOcean(const uint32_t c) const { return (drains(c) & drain::DIRECTION)==drain::OCEAN; }

  ///Position in the perimeter of a cell
  uint32_t perimeterIndex(const uint32_t c) const { return size.index(c%size.width, c/size.width); }

  ///Find channels which begin by lowering `c`. This sets the parts of `p` which are for
  ///channels. If channels as low as `enough` are found, there's no need for lower ones.
  void findChannels(uint32_t c, Passage<T> &p, const T enough) const {
    uint32_t length = 0;
    T floor         = std::numeric_limits<T>::lowest();
    while(true){
      if(!p.channels.empty() && p.channels.back().level<=enough)
        return;
      if(limits.length-length<unit)
        return;
      length += unit;
      floor   = std::max(floor, LowestAllowed(dem(c), limits.depth));
      if(!p.channels.empty() && floor>=p.channels.back().level)
        return; //Digging any farther can't help
      if(drainsToOcean(c)){
        AddChannel(p.channels, length, floor);
        return;
      }
      if(drains(c) & drain::EXITS){
        p.exit    = perimeterIndex(c);
        p.crosses = true;
        p.length  = length;
        p.floor   = floor;
        return;
      }
      //If the next cell isn't lower, then this isn't a place where channels can end
      const bool rises = drains(c) & drain::RISES;
      c = next(c);
      if(!rises)
        AddChannel(p.channels, length, std::max(floor, dem(c)));
    }
  }

  ///Find ways of draining a pool which contains `c`. This sets the parts of `p` which are
  ///for pools.
  void findOutflow(uint32_t c, Passage<T> &p){
    //The pool rises along the tree until reaching the top, where water would spill over
    climb.clear();
    while(true){
      climb.push_back(dem(c));
      if(!(drains(c) & drain::RISES) || (drains(c) & drain::EXITS))
        break;
      c = next(c);
    }
    p.climbs = drains(c) & drain::RISES;

    //Channels which end just after the top. They can begin anywhere before it.
    const T floor = LowestAllowed(climb.back(), limits.depth);
    begins.clear();
    begins.push_back({0, climb.back()});
    uint32_t length = 0;
    for(size_t i=climb.size()-1;i>0 && begins.back().level>floor && limits.length-length>=unit;i--){
      length += unit;
      AddChannel(begins, length, std::max(climb[i-1], floor));
    }

    if(drainsToOcean(c)){
      p.level = begins.back().level;
    } else if(drains(c) & drain::EXITS){
      p.exit    = perimeterIndex(c);
      p.outflow = begins;
    } else {
      c = next(c);
      after.channels.assign(1, {0, dem(c)});
      after.crosses = false;
      findChannels(c, after, std::max(climb.front(), floor));
      p.level = BestLevel(begins, after.channels, limits.length);
      if(after.crosses){
        p.exit = after.exit;
        AddExtended(p.outflow, begins, after.length, after.floor, limits.length);
      }
    }
  }

 private:
  const Array2D<T> &dem;
  const Array2D<uint8_t> &drains;
  const BreachLimits limits;
  const std::array<int64_t, 9> offsets;
  const TileSize size;
  const uint32_t unit; //What each cell adds to the length of a channel

  //These are only here to avoid allocating memory for each pit
  std::vector<T> climb;
  Channels<T> begins;
  Passage<T> after;
};

///Mark a cell as being RELIEVED along with any others to which this applies. Returns the
///last of them.
template<class T>
uint32_t Relieve(const Array2D<T> &dem, Array2D<uint8_t> &drains, const std::array<int64_t, 9> &offsets, uint32_t c){
  while(!(drains(c) & drain::RELIEVED)){
    drains(c) |= drain::RELIEVED;
    const auto n = drains(c) & drain::DIRECTION;
    if((drains(c) & drain::EXITS) || n==drain::OCEAN || dem(c+offsets[n])!=dem(c))
      break;
    c += offsets[n];
  }
  return c;
}

/**
  @brief Lower the cells of a channel within a tile

  @param[in] c      Where to start
  @param[in] level  Elevation to lower cells to
  @param[in] begun  If not, water may have to rise to `level` before the channel begins
  @param[in] leave  `leave(c, begun)` is called if the channel leaves the tile
*/
template<class T, class F>
void Carve(
  Array2D<T> &dem, const Array2D<uint8_t> &drains, const std::array<int64_t, 9> &offsets,
  uint32_t c, const T level, bool begun, const F leave
){
  while(true){
    //Cells may have been lowered by other channels. If one of those is at least as low
    //as this one, then it takes care of whatever is downstream.
    if(dem(c)>level){
      dem(c) = level;
      begun  = true;
    } else if(begun || !(drains(c) & drain::RISES)){
      return;
    }
    const auto n = drains(c) & drain::DIRECTION;
    if(n==drain::OCEAN)
      return;
    if(drains(c) & drain::EXITS){
      leave(c, begun);
      return;
    }
    c += offsets[n];
  }
}

///Find the cell in another tile to which each cell of a tile's perimeter drains.
///Calls `f(i, cell)`, where `i` is the position in the perimeter.
template<class F>
void ForExits(const TileLayout &layout, const size_t tile, const TileSize &size, const std::vector<uint8_t> &drains, const F f){
  size.forPerimeter([&](const int x, const int y){
    const auto i = size.index(x,y);
    if(!(drains[i] & drain::EXITS))
      return;
    const auto n  = drains[i] & drain::DIRECTION;
    const auto to = layout.outside(tile, x+d8x[n], y+d8y[n]);
    if(!to)
      throw std::invalid_argument("The drainage tree leads to a missing tile!");
    f(i, *to);
  });
}

}

/**
  @brief Find how far water entering a tile could be lowered

  Local minima are only pits if water is really stuck there. Flat areas complicate this,
  since water could leave elsewhere along their edge. Thus, a cell is marked as RELIEVED
  if a lower cell drains through it, or if this is so for a cell which is just as high
  and drains to it. (A lower cell which drains through this one is one to which water
  could move.) Pits are cells whose next cell is higher and which aren't RELIEVED.

  @param[in]     dem       A tile's elevations
  @param[in,out] drains    Directions from FinishTree()
  @param[in]     solution  This tile's solution from SolveTree()
  @param[in]     limits    Limits on the channels

  @return A summary of the tile for use by SolveChannels()
*/
template<class T>
ChannelSummary<T> SummarizeChannels(
  const Array2D<T> &dem, Array2D<uint8_t> &drains, const TreeSolution<T> &solution, const BreachLimits &limits
){
  limits.validate();
  const auto offsets = detail::NeighbourOffsets(dem);

  ChannelSummary<T> ret;
  ret.size = {dem.width(), dem.height()};

  for(uint32_t c=0;c<static_cast<uint32_t>(dem.size());c++){
    const uint8_t d = drains(c);
    if(!(d & drain::RISES) || (d & drain::EXITS))
      continue;
    const uint32_t next = c+offsets[d & drain::DIRECTION];
    if(dem(next)>dem(c))
      detail::Relieve(dem, drains, offsets, next);
  }

  detail::ChannelFinder<T> finder(dem, drains, limits);

  ret.size.forPerimeter([&](const int x, const int y){
    const auto i     = ret.size.index(x,y);
    const uint32_t c = dem.xyToI(x,y);
    ret.drains.push_back(drains(c));
    ret.elevations.push_back(dem(c));
    ret.relieves.push_back(Passage<T>::NOWHERE);

    const auto entry = solution.entries.at(i);
    if(entry==TreeSolution<T>::NOT_ENTERED)
      return;

    uint32_t last = c;
    while(!(drains(last) & drain::EXITS) && !finder.drainsToOcean(last) && dem(finder.next(last))==dem(last))
      last = finder.next(last);
    if(drains(last) & drain::EXITS)
      ret.relieves.back() = finder.perimeterIndex(last);

    Passage<T> p;
    p.entry = i;
    finder.findChannels(c, p, std::numeric_limits<T>::lowest());
    if(entry==TreeSolution<T>::UPWARD)
      finder.findOutflow(c, p);
    ret.passages.push_back(std::move(p));
  });

  return ret;
}

/**
  @brief Find how far water leaving each tile could be lowered

  @param[in] tiles       Summary of each tile, arranged as for SolveTree()
  @param[in] grid_width  Number of tiles in each row
  @param[in] limits      Limits on the channels

  @return For each tile, the solution for use by SummarizeCarving()
*/
template<class T>
std::vector<ChannelSolution<T>> SolveChannels(
  const std::vector<ChannelSummary<T>> &tiles, const int grid_width, const BreachLimits &limits
){
  constexpr uint32_t NOWHERE = Passage<T>::NOWHERE;

  std::vector<TileSize> sizes;
  for(const auto &tile: tiles)
    sizes.push_back(tile.size);
  const TileLayout layout(sizes, grid_width);

  std::vector<ChannelSolution<T>> ret(tiles.size());

  struct Cell {
    uint32_t tile;
    uint32_t index;
  };
  std::vector<std::vector<Cell>> receivers(tiles.size());      //Cell of another tile that a cell drains to
  std::vector<std::vector<uint32_t>> passage_at(tiles.size()); //Position in the list of passages
  for(size_t t=0;t<tiles.size();t++){
    receivers[t].resize(sizes[t].perimeter(), {NOWHERE, 0});
    passage_at[t].resize(sizes[t].perimeter(), NOWHERE);
    detail::ForExits(layout, t, sizes[t], tiles[t].drains, [&](const uint32_t i, const TileLayout::Cell &to){
      receivers[t][i] = {static_cast<uint32_t>(to.tile), sizes[to.tile].index(to.x, to.y)};
    });
    for(uint32_t p=0;p<tiles[t].passages.size();p++){
      passage_at[t][tiles[t].passages[p].entry] = p;
      ret[t].entries.push_back(tiles[t].passages[p].entry);
    }
  }

  //Relief moves down the tree
  {
    std::vector<std::vector<uint8_t>> relieved(tiles.size());
    std::vector<Cell> open;
    const auto relieve = [&](const Cell from){
      const auto to = receivers[from.tile][from.index];
      if(relieved[to.tile][to.index])
        return;
      relieved[to.tile][to.index] = true;
      ret[to.tile].relieved.push_back(to.index);
      const auto exit = tiles[to.tile].relieves[to.index];
      if(exit==NOWHERE)
        return;
      const auto next = receivers[to.tile][exit];
      if(tiles[next.tile].elevations[next.index]==tiles[to.tile].elevations[exit])
        open.push_back({to.tile, exit});
    };
    for(size_t t=0;t<tiles.size();t++)
      relieved[t].resize(sizes[t].perimeter(), false);
    for(uint32_t t=0;t<tiles.size();t++)
    for(uint32_t i=0;i<receivers[t].size();i++){
      const auto to = receivers[t][i];
      if(to.tile==NOWHERE)
        continue;
      const auto z  = tiles[t].elevations[i];
      const auto oz = tiles[to.tile].elevations[to.index];
      if(z<oz || (z==oz && (tiles[t].drains[i] & drain::RELIEVED)))
        open.push_back({t, i});
      while(!open.empty()){
        const auto c = open.back();
        open.pop_back();
        relieve(c);
      }
    }
  }

  //Combine passages, working up the tree. Each has to wait for the one which follows it.
  std::vector<std::vector<Beyond<T>>> results(tiles.size()); //For each passage, as seen by those before it
  std::vector<std::vector<std::vector<Cell>>> waiting(tiles.size());
  std::vector<Cell> ready; //Here, `index` is the position in the list of passages
  for(size_t t=0;t<tiles.size();t++){
    results[t].resize(tiles[t].passages.size());
    waiting[t].resize(tiles[t].passages.size());
  }
  for(uint32_t t=0;t<tiles.size();t++)
  for(uint32_t p=0;p<tiles[t].passages.size();p++){
    const auto exit = tiles[t].passages[p].exit;
    if(exit==NOWHERE){
      ready.push_back({t, p});
    } else {
      const auto to = receivers[t][exit];
      waiting[to.tile][passage_at[to.tile][to.index]].push_back({t, p});
    }
  }
  while(!ready.empty()){
    const auto c = ready.back();
    ready.pop_back();
    const auto &tile = tiles[c.tile];
    const auto &p    = tile.passages[c.index];
    auto &result     = results[c.tile][c.index];
    result.elevation = tile.elevations[p.entry];
    result.channels  = p.channels;
    result.level     = p.level;
    if(p.exit!=NOWHERE){
      const auto to          = receivers[c.tile][p.exit];
      const auto &beyond     = results[to.tile][passage_at[to.tile][to.index]];
      const auto exit_height = tile.elevations[p.exit];
      if(p.crosses)
        detail::AddExtended(result.channels, detail::ChannelsBeyond(beyond, exit_height), p.length, p.floor, limits.length);
      result.level = detail::PoolLevel(p, beyond, exit_height, limits.length);
    }
    for(const auto &w: waiting[c.tile][c.index])
      ready.push_back(w);
  }

  for(size_t t=0;t<tiles.size();t++)
  for(uint32_t i=0;i<receivers[t].size();i++){
    const auto to = receivers[t][i];
    if(to.tile==NOWHERE)
      continue;
    ret[t].beyond.push_back(results[to.tile][passage_at[to.tile][to.index]]);
    ret[t].beyond.back().exit = i;
  }

  return ret;
}

/**
  @brief Choose the channel of each depression whose pit is in a tile and carve the parts
         which are in the same tile

  @param[in,out] dem       The tile's elevations
  @param[in,out] drains    Directions from SummarizeChannels()
  @param[in]     solution  This tile's solution from SolveChannels()
  @param[in]     limits    Limits on the channels

  @return A summary of the tile for use by SolveCarving()
*/
template<class T>
CarveSummary<T> SummarizeCarving(
  Array2D<T> &dem, Array2D<uint8_t> &drains, const ChannelSolution<T> &solution, const BreachLimits &limits
){
  using detail::PoolLevel;
  constexpr uint32_t NOWHERE = Passage<T>::NOWHERE;
  constexpr T NONE           = CarveSummary<T>::NONE;
  const auto offsets         = detail::NeighbourOffsets(dem);

  CarveSummary<T> ret;
  ret.size = {dem.width(), dem.height()};
  ret.channels.resize(ret.size.perimeter(), NONE);
  ret.pools.resize(ret.size.perimeter(), NONE);

  std::vector<uint32_t> perimeter_cells;
  ret.size.forPerimeter([&](const int x, const int y){
    perimeter_cells.push_back(dem.xyToI(x,y));
  });

  for(const auto i: solution.relieved)
    detail::Relieve(dem, drains, offsets, perimeter_cells.at(i));

  std::vector<uint32_t> beyond_at(ret.size.perimeter(), NOWHERE);
  for(uint32_t b=0;b<solution.beyond.size();b++)
    beyond_at.at(solution.beyond[b].exit) = b;

  detail::ChannelFinder<T> finder(dem, drains, limits);

  //Channels have to be chosen before any are carved, since this changes the elevations
  std::vector<std::pair<uint32_t, T>> channels; //Pits and the levels of their channels
  Passage<T> p;
  for(uint32_t c=0;c<static_cast<uint32_t>(dem.size());c++){
    const uint8_t d = drains(c);
    if(!(d & drain::RISES) || (d & drain::RELIEVED))
      continue;
    const auto next_elevation = (d & drain::EXITS)
      ? solution.beyond[beyond_at[finder.perimeterIndex(c)]].elevation
      : dem(finder.next(c));
    if(next_elevation==dem(c))
      continue; //Another cell of this flat area is the pit

    p.exit  = NOWHERE;
    p.level = Passage<T>::UNDRAINED;
    p.outflow.clear();
    finder.findOutflow(c, p);
    const T level = p.exit==NOWHERE
      ? p.level
      : PoolLevel(p, solution.beyond[beyond_at[p.exit]], dem(perimeter_cells[p.exit]), limits.length);
    if(limits.partial || level==dem(c))
      channels.emplace_back(c, level);
  }

  for(const auto &[pit, level]: channels)
    detail::Carve(dem, drains, offsets, pit, level, false, [&, level=level](const uint32_t c, const bool begun){
      auto &leaving = (begun ? ret.channels : ret.pools)[finder.perimeterIndex(c)];
      leaving       = std::min(leaving, level);
    });

  for(const auto i: solution.entries){
    typename CarveSummary<T>::Crossing crossing;
    crossing.entry   = i;
    crossing.channel = NONE;
    crossing.pool    = NONE;
    bool pooling     = true;  //Whether the water might still be rising
    uint32_t length  = 0;     //Cells which any channel which gets this far must've lowered
    uint32_t c       = perimeter_cells.at(i);
    while(true){
      crossing.channel = std::min(crossing.channel, dem(c));
      pooling          = pooling && (drains(c) & drain::RISES);
      if(!pooling){
        crossing.pool = std::min(crossing.pool, dem(c));
        if(length++==limits.length)
          break;
      }
      if(finder.drainsToOcean(c))
        break;
      if(drains(c) & drain::EXITS){
        crossing.exit = finder.perimeterIndex(c);
        ret.crossings.push_back(crossing);
        break;
      }
      c = finder.next(c);
    }
  }

  for(const auto c: perimeter_cells){
    ret.drains.push_back(drains(c));
    ret.elevations.push_back(dem(c));
  }

  return ret;
}

/**
  @brief Find the channels which enter each tile

  @param[in] tiles       Summary of each tile, arranged as for SolveTree()
  @param[in] grid_width  Number of tiles in each row

  @return For each tile, the solution for use by FinishCarving()
*/
template<class T>
std::vector<CarveSolution<T>> SolveCarving(const std::vector<CarveSummary<T>> &tiles, const int grid_width){
  using Crossing             = typename CarveSummary<T>::Crossing;
  constexpr T NONE           = CarveSummary<T>::NONE;
  constexpr uint32_t NOWHERE = std::numeric_limits<uint32_t>::max();

  std::vector<TileSize> sizes;
  for(const auto &tile: tiles)
    sizes.push_back(tile.size);
  const TileLayout layout(sizes, grid_width);

  //A channel which is about to enter a tile
  struct Entering {
    T level;
    uint32_t tile;
    uint32_t index;
    bool begun;
    bool operator>(const Entering &o) const { return level>o.level; }
  };
  std::priority_queue<Entering, std::vector<Entering>, std::greater<Entering>> open;

  std::vector<CarveSolution<T>> ret(tiles.size());
  std::vector<std::vector<uint32_t>> crossing_at(tiles.size());
  std::vector<std::vector<std::pair<uint32_t,uint32_t>>> receivers(tiles.size());
  for(size_t t=0;t<tiles.size();t++){
    const auto &tile = tiles[t];
    ret[t].channels.resize(sizes[t].perimeter(), NONE);
    ret[t].pools.resize(sizes[t].perimeter(), NONE);
    crossing_at[t].resize(sizes[t].perimeter(), NOWHERE);
    for(uint32_t i=0;i<tile.crossings.size();i++)
      crossing_at[t][tile.crossings[i].entry] = i;
    receivers[t].resize(sizes[t].perimeter());
    detail::ForExits(layout, t, sizes[t], tile.drains, [&](const uint32_t i, const TileLayout::Cell &to){
      const auto ti   = static_cast<uint32_t>(to.tile);
      const auto oi   = sizes[ti].index(to.x, to.y);
      receivers[t][i] = {ti, oi};
      if(tile.channels[i]!=NONE)
        open.push({tile.channels[i], ti, oi, true});
      if(tile.pools[i]!=NONE)
        open.push({tile.pools[i], ti, oi, false});
    });
  }

  //Lower channels go at least as far as higher ones, so only the lowest matters. Since
  //we consider the lowest first, this is the first one to arrive.
  while(!open.empty()){
    const auto c = open.top();
    open.pop();
    auto &entering = (c.begun ? ret[c.tile].channels : ret[c.tile].pools)[c.index];
    if(c.level>=entering)
      continue;
    entering = c.level;

    const auto at = crossing_at[c.tile][c.index];
    if(at==NOWHERE)
      continue;
    const Crossing &crossing = tiles[c.tile].crossings[at];
    if(c.level>=(c.begun ? crossing.channel : crossing.pool))
      continue;
    const auto [tile, index] = receivers[c.tile][crossing.exit];
    open.push({c.level, tile, index, c.begun || tiles[c.tile].elevations[crossing.exit]>c.level});
  }

  return ret;
}

/**
  @brief Carve the parts of channels which come from other tiles

  @param[in,out] dem       The tile's elevations from SummarizeCarving()
  @param[in]     drains    Directions from SummarizeCarving()
  @param[in]     solution  This tile's solution from SolveCarving()
*/
template<class T>
void FinishCarving(Array2D<T> &dem, const Array2D<uint8_t> &drains, const CarveSolution<T> &solution){
  const auto offsets = detail::NeighbourOffsets(dem);
  const TileSize size{dem.width(), dem.height()};
  size.forPerimeter([&](const int x, const int y){
    const auto i = size.index(x,y);
    for(const bool begun: {true, false}){
      const T level = (begun ? solution.channels : solution.pools).at(i);
      if(level!=CarveSummary<T>::NONE)
        detail::Carve(dem, drains, offsets, dem.xyToI(x,y), level, begun, [](uint32_t, bool){});
    }
  });
}

/**
  @brief Drain depressions using channels of limited length and depth

  Depressions which can't be drained within the limits remain, though they may be
  shallower. To eliminate them, use FillDepressions() on the result.

  @param[in,out] dem     Elevations
  @param[in]     limits  Limits on the channels
*/
template<Topology topo, class T>
void BreachDepressionsWithLimits(Array2D<T> &dem, const BreachLimits &limits){
  if(dem.empty())
    return;
  Array2D<uint8_t> drains;
  const auto tree     = SolveTree<topo>(std::vector{SummarizeTree<topo>(dem, drains)}, 1).front();
  FinishTree<topo>(dem, drains, tree);
  const auto channels = SolveChannels(std::vector{SummarizeChannels(dem, drains, tree, limits)}, 1, limits).front();
  SummarizeCarving(dem, drains, channels, limits);
}

}
