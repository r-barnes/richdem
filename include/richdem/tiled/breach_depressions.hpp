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

    * doesn't lower any cell by more than BreachOptions::depth and
    * doesn't lower more than BreachOptions::length cells.

  Without limits, this is complete breaching. If the limits prevent a depression from
  being drained completely, then a shallower depression is left behind. Filling the
  result eliminates it.

  A depression's channel depends only on the original elevations along its path. Where
  channels overlap, the lowest level wins. The result therefore depends neither on the
  order in which depressions are considered nor on how the DEM is divided into tiles.

  Channels can be made to slope: BreachOptions::gradient is how far they fall with each cell.
  A channel's level is then what it would be at the pit, and it's lower by the gradient for
  each cell between there and where the channel is. (If the bottom of the depression is flat,
  its pit is the cell by which the drainage tree leaves it.) This takes no more work than making flat
  channels. If we raise each cell of a path by the gradient times its distance from the pit,
  then the sloping channel becomes flat, and we're back to the original problem. Levels are
  said to be *relative to* the cell from which distances are measured.

  Rounding could make parts of a gentle slope flat, so the levels of sloping channels are
  multiples of a power of two which is no more than half of the gradient. These can be added
  and subtracted exactly, so the result still doesn't depend on the tiling. Only channels
  slope. Other flat areas, including the bottoms of depressions and those which are created
  by filling, stay flat.

  The steps are

    1. summarize_tree(), solve_tree(), and finish_tree() find the drainage tree.
    2. summarize_channels() and solve_channels() find out how far water which leaves each
       tile could be lowered by digging in the tiles beyond.
    3. summarize_carving() decides on the channels of each depression and carves the parts
       which are in the same tile. solve_carving() finds the parts in other tiles.
    4. finish_carving() carves those.

  Hence, no matter how many tiles a channel crosses, each tile is visited four times and
  its neighbours are consulted three times. breach_depressions_with_limits() does all of
  this for a DEM which is in memory.

  The size of the first and last summaries is proportional to a tile's perimeter. So is
  that of the second if the length of channels isn't limited. If it is, there are also up
  to BreachOptions::length values for each place where the drainage tree enters a tile.
*/
#pragma once

#include <richdem/common/array2d.hpp>
#include <richdem/common/constants.hpp>
#include <richdem/flowmet/elevation_drop.hpp>
#include <richdem/tiled/drainage_tree.hpp>
#include <richdem/tiled/layout.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <limits>
#include <queue>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

namespace richdem::tiled {

///Limits on the channels made by breaching
struct BreachOptions {
  static constexpr uint32_t UNLIMITED = std::numeric_limits<uint32_t>::max();

  double depth    = std::numeric_limits<double>::infinity(); ///< Greatest amount by which a cell can be lowered
  uint32_t length = UNLIMITED; ///< Greatest number of cells which a depression's channel can lower
  bool partial    = true;      ///< If false, depressions which can't be drained completely are left alone

  ///How far channels fall with each cell, regardless of whether they move diagonally. If
  ///this isn't zero, it's rounded up to a number with few digits, which is at most 1.5 times
  ///as large, and elevations must be floating-point.
  double gradient = 0;

  void validate() const {
    if(!(depth>=0)){
      throw std::invalid_argument("The depth of channels must be limited to a non-negative number!");
    }
    if(!(gradient>=0) || std::isinf(gradient)){
      throw std::invalid_argument("The gradient of channels must be a non-negative number!");
    }
  }
};

///Used for the levels of channels
template<class T>
using level_t = std::conditional_t<std::is_integral_v<T>, T, double>;

///A choice of how much to dig: `level` is the lowest that water can be drained to by
///lowering `length` cells
template<class T>
struct Channel {
  uint32_t length  = 0;
  level_t<T> level = 0;

  template<class Archive>
  void serialize(Archive &ar){ ar(length, level); }
};

///Choices for which each is longer and lower than the previous one. If lengths aren't
///limited, they're all zero, so there's at most one choice.
template<class T>
using Channels = std::vector<Channel<T>>;

///What digging within a tile can do for water which begins at one of its cells. Levels are
///relative to that cell.
template<class T>
struct Passage {
  static constexpr uint32_t NOWHERE = std::numeric_limits<uint32_t>::max();
  static constexpr level_t<T> UNDRAINED = std::numeric_limits<level_t<T>>::max();

  uint32_t entry = 0;       ///< Cell of the perimeter at which water enters the tile
  uint32_t exit  = NOWHERE; ///< Cell of the perimeter at which it leaves, if this matters
  uint64_t steps = 0;       ///< Distance to the exit, in cells

  //For channels which have already begun when they reach this cell, so that it has to be
  //lowered too
  Channels<T> channels;     ///< Those which end within the tile
  bool crosses    = false;  ///< Whether channels can continue into the next tile
  uint32_t length = 0;      ///< How many cells are lowered by those which do
  level_t<T> floor = 0;     ///< Lowest level which these cells permit

  //For a pool of water which is at least as high as this cell
  level_t<T> level = UNDRAINED; ///< Lowest level possible using channels which end within the tile
  Channels<T> outflow;      ///< Ways of draining the pool into the next tile
  bool climbs = false;      ///< Whether the pool can also extend into the next tile

  template<class Archive>
  void serialize(Archive &ar){
    ar(entry, exit, steps, channels, crosses, length, floor, level, outflow, climbs);
  }
};

///What digging beyond a tile can do for water which leaves it. Levels are relative to the
///next cell.
template<class T>
struct Beyond {
  uint32_t exit = 0;    ///< Cell of the perimeter at which the water leaves
  T elevation   = 0;    ///< Elevation of the next cell
  Channels<T> channels; ///< Choices for channels which lower the next cell
  level_t<T> level = 0; ///< Lowest level for a pool which extends into the next cell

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
  static constexpr level_t<T> NONE = std::numeric_limits<level_t<T>>::max();

  ///How low the cells are between where the tree enters and leaves a tile
  struct Crossing {
    uint32_t entry = 0;
    uint32_t exit  = 0;
    uint64_t steps = 0;     ///< Distance between them, in cells
    level_t<T> channel = 0; ///< Channels below this level, relative to the entry, cross the tile
    level_t<T> pool    = 0; ///< As above, but for channels which might not have begun yet

    template<class Archive>
    void serialize(Archive &ar){ ar(entry, exit, steps, channel, pool); }
  };

  TileSize size;
  //One element for each cell of the tile's perimeter; see TileSize
  std::vector<uint8_t> drains; ///< See tiled::drain
  std::vector<T> elevations;   ///< After carving
  std::vector<level_t<T>> channels; ///< Level, relative to the cell, of the lowest channel which leaves here, or NONE
  std::vector<level_t<T>> pools;    ///< As above, but for channels which haven't begun yet
  std::vector<Crossing> crossings;

  template<class Archive>
  void serialize(Archive &ar){ ar(size, drains, elevations, channels, pools, crossings); }
};

///Channels which enter a tile from others. The vectors have one element for each cell of
///the tile's perimeter and are as in CarveSummary.
template<class T>
struct CarveSolution {
  std::vector<level_t<T>> channels;
  std::vector<level_t<T>> pools;

  template<class Archive>
  void serialize(Archive &ar){ ar(channels, pools); }
};

namespace detail {

///Converts between elevations and the levels of channels
template<class T>
class Gradient {
 public:
  explicit Gradient(const double gradient){
    if(gradient==0){
      return;
    }
    if constexpr(std::is_integral_v<T>){
      throw std::invalid_argument("Channels can only have a gradient if elevations are floating-point!");
    }
    unit  = std::exp2(std::floor(std::log2(gradient/2)));
    slope = std::ceil(gradient/unit)*unit;
    if(!(unit>0)){
      throw std::invalid_argument("The gradient is too small!");
    }
  }

  ///Level relative to a cell which is `steps` cells before one at which it's `level`
  level_t<T> before(const level_t<T> level, const uint64_t steps) const {
    if constexpr(std::is_integral_v<T>){
      return level;
    } else {
      return level+slope*static_cast<double>(steps);
    }
  }

  ///The reverse of before()
  level_t<T> after(const level_t<T> level, const uint64_t steps) const {
    if constexpr(std::is_integral_v<T>){
      return level;
    } else {
      return level-slope*static_cast<double>(steps);
    }
  }

  ///Lowest level which isn't below an elevation
  level_t<T> level(const T elevation) const {
    if constexpr(!std::is_integral_v<T>){
      if(slope>0){
        return std::ceil(elevation/unit)*unit;
      }
    }
    return elevation;
  }

  ///Make sure that channels near this elevation can be represented exactly
  void check(const T elevation) const {
    if constexpr(!std::is_integral_v<T>){
      if(slope>0 && std::abs(static_cast<double>(elevation))>std::ldexp(unit, std::numeric_limits<T>::digits)){
        throw std::invalid_argument(
          "The type of the elevations isn't precise enough for a gradient of "+std::to_string(slope)
          +" at an elevation of "+std::to_string(elevation)+". Use a larger gradient or a more precise type."
        );
      }
    }
  }

 private:
  double slope = 0;
  double unit  = 0; //All levels are multiples of this, unless there's no slope
};

///Add a choice which is at least as long as the others
template<class T>
void add_channel(Channels<T> &channels, const uint32_t length, const level_t<T> level){
  if(!channels.empty()){
    if(level>=channels.back().level){
      return;
    }
    if(length==channels.back().length){
      channels.pop_back();
    }
  }
  channels.push_back({length, level});
}

///Extend channels by `length` cells which don't permit levels below `floor`
template<class T>
void add_extended(
  Channels<T> &to, const Channels<T> &channels, const uint32_t length, const level_t<T> floor, const uint32_t limit
){
  for(const auto &c: channels){
    if(c.length>limit-length){
      break;
    }
    add_channel(to, c.length+length, std::max(c.level, floor));
  }
}

///Lowest level possible if a channel's two ends are chosen separately
template<class T>
level_t<T> best_level(const Channels<T> &a, const Channels<T> &b, const uint32_t limit){
  auto ret = Passage<T>::UNDRAINED;
  auto j   = b.size();
  for(const auto &c: a){
    while(j>0 && b[j-1].length>limit-c.length)
      j--;
    if(j==0){
      break;
    }
    ret = std::min(ret, std::max(c.level, b[j-1].level));
  }
  return ret;
}

///All of the ways of draining water which leaves a tile, given where it was before that.
///Levels are relative to where the passage begins.
template<class T>
Channels<T> channels_beyond(const Passage<T> &p, const Beyond<T> &beyond, const T exit_elevation, const Gradient<T> &gradient){
  Channels<T> ret;
  if(beyond.elevation<exit_elevation){ //No need to dig any farther
    ret.push_back({0, gradient.before(gradient.level(beyond.elevation), p.steps+1)});
  }
  for(const auto &c: beyond.channels)
    add_channel(ret, c.length, gradient.before(c.level, p.steps+1));
  return ret;
}

///Lowest level for a pool, considering what can be done beyond the tile
template<class T>
level_t<T> pool_level(
  const Passage<T> &p, const Beyond<T> &beyond, const T exit_elevation, const Gradient<T> &gradient, const uint32_t limit
){
  auto ret = std::min(p.level, best_level(p.outflow, channels_beyond(p, beyond, exit_elevation, gradient), limit));
  if(p.climbs){
    ret = std::min(ret, gradient.before(beyond.level, p.steps+1));
  }
  return ret;
}

///Explores the drainage tree within a tile
template<class T>
class ChannelFinder {
 public:
  ChannelFinder(const Array2D<T> &dem, const Array2D<uint8_t> &drains, const BreachOptions &options)
    : dem(dem), drains(drains), options(options), gradient(options.gradient), offsets(neighbour_offsets(dem)),
      size{dem.width(), dem.height()}, unit(options.length==BreachOptions::UNLIMITED ? 0 : 1) {}

  ///The next cell in the same tile, if there is one
  uint32_t next(const uint32_t c) const { return c+offsets[drains(c) & drain::DIRECTION]; }

  bool drains_to_ocean(const uint32_t c) const { return (drains(c) & drain::DIRECTION)==drain::OCEAN; }

  ///Position in the perimeter of a cell
  uint32_t perimeter_index(const uint32_t c) const { return size.index(c%size.width, c/size.width); }

  ///Find channels which begin by lowering `c`. This sets the parts of `p` which are for
  ///channels. If channels as low as `enough` are found, there's no need for lower ones.
  ///Levels are relative to a cell which is `steps` cells earlier.
  void find_channels(uint32_t c, uint64_t steps, Passage<T> &p, const level_t<T> enough) const {
    uint32_t length = 0;
    auto floor      = std::numeric_limits<level_t<T>>::lowest();
    while(true){
      if(!p.channels.empty() && p.channels.back().level<=enough){
        return;
      }
      if(options.length-length<unit){
        return;
      }
      length += unit;
      floor   = std::max(floor, floor_at(dem(c), steps));
      if(!p.channels.empty() && floor>=p.channels.back().level){
        return; //Digging any farther can't help
      }
      if(drains_to_ocean(c)){
        add_channel(p.channels, length, floor);
        return;
      }
      if(drains(c) & drain::EXITS){
        p.exit    = perimeter_index(c);
        p.steps   = steps;
        p.crosses = true;
        p.length  = length;
        p.floor   = floor;
        return;
      }
      //If the next cell isn't lower, then this isn't a place where channels can end
      const bool rises = drains(c) & drain::RISES;
      c = next(c);
      steps++;
      if(!rises){
        add_channel(p.channels, length, std::max(floor, level_at(dem(c), steps)));
      }
    }
  }

  ///Find ways of draining a pool which contains `c`. This sets the parts of `p` which are
  ///for pools. Levels are relative to `c`.
  void find_outflow(uint32_t c, Passage<T> &p){
    //The pool rises along the tree until reaching the top, where water would spill over
    climb.clear();
    while(true){
      climb.push_back(level_at(dem(c), climb.size()));
      if(!(drains(c) & drain::RISES) || (drains(c) & drain::EXITS)){
        break;
      }
      c = next(c);
    }
    const uint64_t steps = climb.size()-1;
    p.climbs = drains(c) & drain::RISES;
    if(!p.climbs){
      p.level = climb.back(); //There's no need for a channel
    }

    //Channels which end just after the top. They can begin anywhere before it.
    const auto floor = floor_at(dem(c), steps);
    begins.clear();
    begins.push_back({0, climb.back()});
    uint32_t length = 0;
    for(size_t i=steps;i>0 && begins.back().level>floor && options.length-length>=unit;i--){
      length += unit;
      add_channel(begins, length, std::max(climb[i-1], floor));
    }

    if(drains_to_ocean(c)){
      p.level = begins.back().level;
    } else if(drains(c) & drain::EXITS){
      p.exit    = perimeter_index(c);
      p.steps   = steps;
      p.outflow = begins;
    } else {
      c = next(c);
      after.channels.assign(1, {0, level_at(dem(c), steps+1)});
      after.crosses = false;
      find_channels(c, steps+1, after, std::max(climb.front(), floor));
      p.level = std::min(p.level, best_level(begins, after.channels, options.length));
      if(after.crosses){
        p.exit  = after.exit;
        p.steps = after.steps;
        add_extended(p.outflow, begins, after.length, after.floor, options.length);
      }
    }
  }

 private:
  const Array2D<T> &dem;
  const Array2D<uint8_t> &drains;
  const BreachOptions options;
  const Gradient<T> gradient;
  const std::array<int64_t, 9> offsets;
  const TileSize size;
  const uint32_t unit; //What each cell adds to the length of a channel

  ///Level at which water stands at an elevation, relative to a cell `steps` cells earlier
  level_t<T> level_at(const T elevation, const uint64_t steps) const {
    return gradient.before(gradient.level(elevation), steps);
  }

  ///Lowest level which doesn't require lowering a cell too much, relative as above
  level_t<T> floor_at(const T elevation, const uint64_t steps) const {
    return level_at(lowest_allowed(elevation, options.depth), steps);
  }

  //These are only here to avoid allocating memory for each pit
  std::vector<level_t<T>> climb;
  Channels<T> begins;
  Passage<T> after;
};

///Mark a cell as being RELIEVED along with any others to which this applies. Returns the
///last of them.
template<class T>
uint32_t relieve(const Array2D<T> &dem, Array2D<uint8_t> &drains, const std::array<int64_t, 9> &offsets, uint32_t c){
  while(!(drains(c) & drain::RELIEVED)){
    drains(c) |= drain::RELIEVED;
    const auto n = drains(c) & drain::DIRECTION;
    if((drains(c) & drain::EXITS) || n==drain::OCEAN || dem(c+offsets[n])!=dem(c)){
      break;
    }
    c += offsets[n];
  }
  return c;
}

/**
  @brief Lower the cells of a channel within a tile

  @param[in] c      Where to start
  @param[in] level  Elevation to lower cells to, relative to `c`
  @param[in] begun  If not, water may have to rise to `level` before the channel begins
  @param[in] leave  `leave(c, level, begun)` is called if the channel leaves the tile
*/
template<class T, class F>
void carve(
  Array2D<T> &dem, const Array2D<uint8_t> &drains, const std::array<int64_t, 9> &offsets,
  uint32_t c, level_t<T> level, bool begun, const Gradient<T> &gradient, const F leave
){
  while(true){
    //Cells may have been lowered by other channels. If one of those is at least as low
    //as this one, then it takes care of whatever is downstream.
    if(dem(c)>level){
      dem(c) = static_cast<T>(level);
      begun  = true;
    } else if(begun || !(drains(c) & drain::RISES)){
      return;
    }
    const auto n = drains(c) & drain::DIRECTION;
    if(n==drain::OCEAN){
      return;
    }
    if(drains(c) & drain::EXITS){
      leave(c, level, begun);
      return;
    }
    c    += offsets[n];
    level = gradient.after(level, 1);
  }
}

///Find the cell in another tile to which each cell of a tile's perimeter drains.
///Calls `f(i, cell)`, where `i` is the position in the perimeter.
template<class F>
void for_exits(const TileLayout &layout, const size_t tile, const TileSize &size, const std::vector<uint8_t> &drains, const F f){
  size.for_perimeter([&](const int x, const int y){
    const auto i = size.index(x,y);
    if(!(drains[i] & drain::EXITS)){
      return;
    }
    const auto n  = drains[i] & drain::DIRECTION;
    const auto to = layout.outside(tile, x+d8x[n], y+d8y[n]);
    if(!to){
      throw std::invalid_argument("The drainage tree leads to a missing tile!");
    }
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
  @param[in,out] drains    Directions from finish_tree()
  @param[in]     solution  This tile's solution from solve_tree()
  @param[in]     options   What the channels must be like

  @return A summary of the tile for use by solve_channels()
*/
template<class T>
ChannelSummary<T> summarize_channels(
  const Array2D<T> &dem, Array2D<uint8_t> &drains, const TreeSolution<T> &solution, const BreachOptions &options
){
  options.validate();
  const detail::Gradient<T> gradient(options.gradient);
  const auto offsets = detail::neighbour_offsets(dem);

  ChannelSummary<T> ret;
  ret.size = {dem.width(), dem.height()};

  for(uint32_t c=0;c<static_cast<uint32_t>(dem.size());c++){
    const uint8_t d = drains(c);
    if(d!=0){
      gradient.check(dem(c));
    }
    if(!(d & drain::RISES) || (d & drain::EXITS)){
      continue;
    }
    const uint32_t next = c+offsets[d & drain::DIRECTION];
    if(dem(next)>dem(c)){
      detail::relieve(dem, drains, offsets, next);
    }
  }

  detail::ChannelFinder<T> finder(dem, drains, options);

  ret.size.for_perimeter([&](const int x, const int y){
    const auto i     = ret.size.index(x,y);
    const uint32_t c = dem.xy_to_i(x,y);
    ret.drains.push_back(drains(c));
    ret.elevations.push_back(dem(c));
    ret.relieves.push_back(Passage<T>::NOWHERE);

    const auto entry = solution.entries.at(i);
    if(entry==TreeSolution<T>::NOT_ENTERED){
      return;
    }

    uint32_t last = c;
    while(!(drains(last) & drain::EXITS) && !finder.drains_to_ocean(last) && dem(finder.next(last))==dem(last))
      last = finder.next(last);
    if(drains(last) & drain::EXITS){
      ret.relieves.back() = finder.perimeter_index(last);
    }

    Passage<T> p;
    p.entry = i;
    finder.find_channels(c, 0, p, std::numeric_limits<level_t<T>>::lowest());
    if(entry==TreeSolution<T>::UPWARD){
      finder.find_outflow(c, p);
    }
    ret.passages.push_back(std::move(p));
  });

  return ret;
}

/**
  @brief Find how far water leaving each tile could be lowered

  @param[in] tiles       Summary of each tile, arranged as for solve_tree()
  @param[in] grid_width  Number of tiles in each row
  @param[in] options      Limits on the channels

  @return For each tile, the solution for use by summarize_carving()
*/
template<class T>
std::vector<ChannelSolution<T>> solve_channels(
  const std::vector<ChannelSummary<T>> &tiles, const int grid_width, const BreachOptions &options
){
  constexpr uint32_t NOWHERE = Passage<T>::NOWHERE;
  const detail::Gradient<T> gradient(options.gradient);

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
    detail::for_exits(layout, t, sizes[t], tiles[t].drains, [&](const uint32_t i, const TileLayout::Cell &to){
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
      if(relieved[to.tile][to.index]){
        return;
      }
      relieved[to.tile][to.index] = true;
      ret[to.tile].relieved.push_back(to.index);
      const auto exit = tiles[to.tile].relieves[to.index];
      if(exit==NOWHERE){
        return;
      }
      const auto next = receivers[to.tile][exit];
      if(tiles[next.tile].elevations[next.index]==tiles[to.tile].elevations[exit]){
        open.push_back({to.tile, exit});
      }
    };
    for(size_t t=0;t<tiles.size();t++)
      relieved[t].resize(sizes[t].perimeter(), false);
    for(uint32_t t=0;t<tiles.size();t++)
    for(uint32_t i=0;i<receivers[t].size();i++){
      const auto to = receivers[t][i];
      if(to.tile==NOWHERE){
        continue;
      }
      const auto z  = tiles[t].elevations[i];
      const auto oz = tiles[to.tile].elevations[to.index];
      if(z<oz || (z==oz && (tiles[t].drains[i] & drain::RELIEVED))){
        open.push_back({t, i});
      }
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
      if(p.crosses){
        detail::add_extended(result.channels, detail::channels_beyond(p, beyond, exit_height, gradient), p.length, p.floor, options.length);
      }
      result.level = detail::pool_level(p, beyond, exit_height, gradient, options.length);
    }
    for(const auto &w: waiting[c.tile][c.index])
      ready.push_back(w);
  }

  for(size_t t=0;t<tiles.size();t++)
  for(uint32_t i=0;i<receivers[t].size();i++){
    const auto to = receivers[t][i];
    if(to.tile==NOWHERE){
      continue;
    }
    ret[t].beyond.push_back(results[to.tile][passage_at[to.tile][to.index]]);
    ret[t].beyond.back().exit = i;
  }

  return ret;
}

/**
  @brief Choose the channel of each depression whose pit is in a tile and carve the parts
         which are in the same tile

  @param[in,out] dem       The tile's elevations
  @param[in,out] drains    Directions from summarize_channels()
  @param[in]     solution  This tile's solution from solve_channels()
  @param[in]     options   What the channels must be like

  @return A summary of the tile for use by solve_carving()
*/
template<class T>
CarveSummary<T> summarize_carving(
  Array2D<T> &dem, Array2D<uint8_t> &drains, const ChannelSolution<T> &solution, const BreachOptions &options
){
  using detail::pool_level;
  constexpr uint32_t NOWHERE = Passage<T>::NOWHERE;
  constexpr auto NONE        = CarveSummary<T>::NONE;
  const auto offsets         = detail::neighbour_offsets(dem);
  const detail::Gradient<T> gradient(options.gradient);

  CarveSummary<T> ret;
  ret.size = {dem.width(), dem.height()};
  ret.channels.resize(ret.size.perimeter(), NONE);
  ret.pools.resize(ret.size.perimeter(), NONE);

  std::vector<uint32_t> perimeter_cells;
  ret.size.for_perimeter([&](const int x, const int y){
    perimeter_cells.push_back(dem.xy_to_i(x,y));
  });

  for(const auto i: solution.relieved)
    detail::relieve(dem, drains, offsets, perimeter_cells.at(i));

  std::vector<uint32_t> beyond_at(ret.size.perimeter(), NOWHERE);
  for(uint32_t b=0;b<solution.beyond.size();b++)
    beyond_at.at(solution.beyond[b].exit) = b;

  detail::ChannelFinder<T> finder(dem, drains, options);

  //Channels have to be chosen before any are carved, since this changes the elevations
  std::vector<std::pair<uint32_t, level_t<T>>> channels; //Pits and the levels of their channels
  Passage<T> p;
  for(uint32_t c=0;c<static_cast<uint32_t>(dem.size());c++){
    const uint8_t d = drains(c);
    if(!(d & drain::RISES) || (d & drain::RELIEVED)){
      continue;
    }
    const auto next_elevation = (d & drain::EXITS)
      ? solution.beyond[beyond_at[finder.perimeter_index(c)]].elevation
      : dem(finder.next(c));
    if(next_elevation==dem(c)){
      continue; //Another cell of this flat area is the pit
    }

    p.exit  = NOWHERE;
    p.level = Passage<T>::UNDRAINED;
    p.outflow.clear();
    finder.find_outflow(c, p);
    const auto level = p.exit==NOWHERE
      ? p.level
      : pool_level(p, solution.beyond[beyond_at[p.exit]], dem(perimeter_cells[p.exit]), gradient, options.length);
    if(options.partial || level==gradient.level(dem(c))){
      channels.emplace_back(c, level);
    }
  }

  for(const auto &[pit, pit_level]: channels)
    detail::carve(dem, drains, offsets, pit, pit_level, false, gradient, [&](const uint32_t c, const level_t<T> level, const bool begun){
      auto &leaving = (begun ? ret.channels : ret.pools)[finder.perimeter_index(c)];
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
      const auto level = gradient.before(gradient.level(dem(c)), crossing.steps);
      crossing.channel = std::min(crossing.channel, level);
      pooling          = pooling && (drains(c) & drain::RISES);
      if(!pooling){
        crossing.pool = std::min(crossing.pool, level);
        if(length++==options.length){
          break;
        }
      }
      if(finder.drains_to_ocean(c)){
        break;
      }
      if(drains(c) & drain::EXITS){
        crossing.exit = finder.perimeter_index(c);
        ret.crossings.push_back(crossing);
        break;
      }
      c = finder.next(c);
      crossing.steps++;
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

  @param[in] tiles       Summary of each tile, arranged as for solve_tree()
  @param[in] grid_width  Number of tiles in each row
  @param[in] options     What the channels must be like

  @return For each tile, the solution for use by finish_carving()
*/
template<class T>
std::vector<CarveSolution<T>> solve_carving(
  const std::vector<CarveSummary<T>> &tiles, const int grid_width, const BreachOptions &options
){
  using Crossing             = typename CarveSummary<T>::Crossing;
  constexpr auto NONE        = CarveSummary<T>::NONE;
  constexpr uint32_t NOWHERE = std::numeric_limits<uint32_t>::max();
  const detail::Gradient<T> gradient(options.gradient);

  std::vector<TileSize> sizes;
  for(const auto &tile: tiles)
    sizes.push_back(tile.size);
  const TileLayout layout(sizes, grid_width);

  //A channel which is about to enter a tile
  struct Entering {
    level_t<T> level; //Relative to the cell it enters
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
    detail::for_exits(layout, t, sizes[t], tile.drains, [&](const uint32_t i, const TileLayout::Cell &to){
      const auto ti   = static_cast<uint32_t>(to.tile);
      const auto oi   = sizes[ti].index(to.x, to.y);
      receivers[t][i] = {ti, oi};
      if(tile.channels[i]!=NONE){
        open.push({gradient.after(tile.channels[i], 1), ti, oi, true});
      }
      if(tile.pools[i]!=NONE){
        open.push({gradient.after(tile.pools[i], 1), ti, oi, false});
      }
    });
  }

  //Lower channels go at least as far as higher ones, so only the lowest matters. We
  //consider the lowest first since this is usually the first one to arrive. If it isn't,
  //which can only happen if channels slope, it replaces the other when it does.
  while(!open.empty()){
    const auto c = open.top();
    open.pop();
    auto &entering = (c.begun ? ret[c.tile].channels : ret[c.tile].pools)[c.index];
    if(c.level>=entering){
      continue;
    }
    entering = c.level;

    const auto at = crossing_at[c.tile][c.index];
    if(at==NOWHERE){
      continue;
    }
    const Crossing &crossing = tiles[c.tile].crossings[at];
    if(c.level>=(c.begun ? crossing.channel : crossing.pool)){
      continue;
    }
    const auto [tile, index] = receivers[c.tile][crossing.exit];
    const auto level = gradient.after(c.level, crossing.steps); //Relative to the exit
    open.push({gradient.after(level, 1), tile, index, c.begun || tiles[c.tile].elevations[crossing.exit]>level});
  }

  return ret;
}

/**
  @brief carve the parts of channels which come from other tiles

  @param[in,out] dem       The tile's elevations from summarize_carving()
  @param[in]     drains    Directions from summarize_carving()
  @param[in]     solution  This tile's solution from solve_carving()
  @param[in]     options   What the channels must be like
*/
template<class T>
void finish_carving(
  Array2D<T> &dem, const Array2D<uint8_t> &drains, const CarveSolution<T> &solution, const BreachOptions &options
){
  const detail::Gradient<T> gradient(options.gradient);
  const auto offsets = detail::neighbour_offsets(dem);
  const TileSize size{dem.width(), dem.height()};
  size.for_perimeter([&](const int x, const int y){
    const auto i = size.index(x,y);
    for(const bool begun: {true, false}){
      const auto level = (begun ? solution.channels : solution.pools).at(i);
      if(level!=CarveSummary<T>::NONE){
        detail::carve(dem, drains, offsets, dem.xy_to_i(x,y), level, begun, gradient, [](uint32_t, level_t<T>, bool){});
      }
    }
  });
}

/**
  @brief Drain depressions using channels of limited length and depth

  Depressions which can't be drained within the limits remain, though they may be
  shallower. To eliminate them, use fill_depressions_in_place() on the result.

  @param[in,out] dem     Elevations
  @param[in]     options  What the channels must be like
*/
template<Topology topo, class T>
void breach_depressions_with_limits(Array2D<T> &dem, const BreachOptions &options){
  if(dem.empty()){
    return;
  }
  Array2D<uint8_t> drains;
  const auto tree     = solve_tree<topo>(std::vector{summarize_tree<topo>(dem, drains)}, 1).front();
  finish_tree<topo>(dem, drains, tree);
  const auto channels = solve_channels(std::vector{summarize_channels(dem, drains, tree, options)}, 1, options).front();
  summarize_carving(dem, drains, channels, options);
}

}
