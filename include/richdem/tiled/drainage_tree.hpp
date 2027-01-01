/**
  @file
  @brief Finds a path out of every depression for DEMs which are divided into tiles

  Treat the grid as a graph. Each cell is linked to its neighbours by edges whose weight
  is the higher of the two elevations, and all of the places to which water is lost
  (NoData, missing tiles, and the outside of the DEM) are a single vertex: the ocean.
  The *drainage tree* is the minimum spanning tree of this graph, rooted at the ocean.
  Following the tree from any cell leads to the ocean without climbing any higher than
  is unavoidable.

  Ties in weight go to the steepest edge and then to the first in row-major order. This
  has two consequences:

    * A cell which has a lower neighbour is always linked to its steepest one. The tree
      therefore consists of the D8 flow directions and the lowest links between the
      basins they form, with the directions reversed between each pit and its outlet.
    * No two edges are equal, so there is only one such tree. It can't depend on how the
      DEM is divided into tiles.

  There are three steps:

    1. summarize_tree() finds the edges of each tile which must be in the tree no matter
       what surrounds the tile. If a group of cells doesn't include any of the tile's
       perimeter, then the lowest edge leaving the group is such an edge. What remains
       undecided is at most one edge for each cell of the perimeter.
    2. solve_tree() decides about those edges and the ones between tiles.
    3. finish_tree() points each cell of a tile along the tree.

  Tiles can be processed in any order, simultaneously, and on different machines.
*/
#pragma once

#include <richdem/common/array2d.hpp>
#include <richdem/common/constants.hpp>
#include <richdem/common/disjoint_dense_int_set.hpp>
#include <richdem/flowmet/elevation_drop.hpp>
#include <richdem/tiled/layout.hpp>

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <utility>
#include <vector>

namespace richdem::tiled {

/**
  @brief Where a cell drains to. The grids produced by finish_tree() hold these.

  The lowest bits are the direction of the next cell: 1-8, as in constants.hpp, or OCEAN.
  They're zero for NoData cells. The remaining bits describe the cell; they allow paths
  to be followed without looking at other tiles.
*/
namespace drain {
  constexpr uint8_t OCEAN     =  9; ///< Direction of cells which drain out of the DEM
  constexpr uint8_t DIRECTION = 15; ///< Mask for the direction
  constexpr uint8_t RISES     = 16; ///< The next cell isn't lower than this one
  constexpr uint8_t EXITS     = 32; ///< The next cell is in another tile
  constexpr uint8_t RELIEVED  = 64; ///< See summarize_channels()
}

///An edge between two cells, which it identifies by the first of them in row-major order
struct TreeEdge {
  uint32_t cell     = 0; ///< Position of the first cell in its tile
  uint8_t direction = 0; ///< Direction of the second cell: 5, 6, 7, or 8

  template<class Archive>
  void serialize(Archive &ar){ ar(cell, direction); }
};

///What a tile needs to tell the others so that the tree can be found. The vectors, other
///than `undecided`, have one element for each cell of the tile's perimeter; see TileSize.
template<class T>
struct TreeSummary {
  ///An edge which is in the tree unless there's a lower way around, by way of other tiles
  struct Undecided {
    uint32_t a = 0; ///< Group of cells linked by the edge. 0 is the ocean and `i+1` is
    uint32_t b = 0; ///< the group which contains cell `i` of the perimeter.
    TreeEdge edge;
    T elevation  = 0;
    double slope = 0;

    template<class Archive>
    void serialize(Archive &ar){ ar(a, b, edge, elevation, slope); }
  };

  TileSize size;
  std::vector<T> elevations;
  std::vector<uint8_t> is_nodata;
  std::vector<uint8_t> by_nodata; ///< Whether the cell is next to NoData in its own tile
  std::vector<Undecided> undecided;

  template<class Archive>
  void serialize(Archive &ar){ ar(size, elevations, is_nodata, by_nodata, undecided); }
};

///What a tile needs to know about the others to find its part of the tree. The vectors,
///other than `edges`, have one element for each cell of the tile's perimeter.
template<class T>
struct TreeSolution {
  ///How the tree enters a tile
  enum Entry : uint8_t {
    NOT_ENTERED,
    DOWNWARD,    ///< Only from higher cells
    UPWARD       ///< From at least one cell which isn't higher
  };

  std::vector<uint8_t> directions; ///< Direction in which the tree leaves the tile, OCEAN, or 0
  std::vector<T> next_elevations;  ///< If the tree leaves the tile here, elevation of the next cell
  std::vector<uint8_t> entries;    ///< How the tree enters the tile here
  std::vector<TreeEdge> edges;     ///< Undecided edges which turned out to be in the tree

  template<class Archive>
  void serialize(Archive &ar){ ar(directions, next_elevations, entries, edges); }
};

namespace detail {

///Neighbours which come after a cell in row-major order. Using only these, each edge
///has a single representation. If water can't move diagonally, only the first 2 apply.
constexpr std::array<uint8_t, 4> LATER_NEIGHBOURS = {{D8_EAST, D8_SOUTH, 6, 8}};

template<Topology topo>
constexpr int LATER_COUNT = topo==Topology::D8 ? 4 : 2;

///Slope of an edge from its higher to its lower cell
template<class T>
double edge_slope(const T a, const T b, const int direction){
  return elevation_drop(std::max(a,b), std::min(a,b))/d8r[direction];
}

///A place in the order in which edges are considered. `cell` is anything whose order is
///the same as the row-major order of the whole DEM.
template<class T>
struct EdgeRank {
  T elevation;
  double slope;
  uint64_t cell;
  uint8_t direction;

  bool operator<(const EdgeRank &o) const {
    if(elevation!=o.elevation){
      return elevation<o.elevation;
    }
    if(slope    !=o.slope    ){
      return slope>o.slope;
    }
    if(cell     !=o.cell     ){
      return cell<o.cell;
    }
    return direction<o.direction;
  }
};

///Distances in memory between a cell and its neighbours
template<class T>
std::array<int64_t, 9> neighbour_offsets(const Array2D<T> &grid){
  std::array<int64_t, 9> ret;
  for(int n=0;n<=8;n++)
    ret[n] = static_cast<int64_t>(d8y[n])*grid.width()+d8x[n];
  return ret;
}

}

/**
  @brief Find the part of the drainage tree which doesn't depend on other tiles

  @param[in]  dem    A tile's elevations
  @param[out] links  The edges found so far, for use by finish_tree()

  @return A summary of the tile for use by solve_tree()
*/
template<Topology topo, class T>
TreeSummary<T> summarize_tree(const Array2D<T> &dem, Array2D<uint8_t> &links){
  using detail::EdgeRank;
  using detail::LATER_NEIGHBOURS;
  constexpr auto dx   = get_dx_for_topology<topo>();
  constexpr auto dy   = get_dy_for_topology<topo>();
  constexpr auto nmax = get_nmax_for_topology<topo>();
  constexpr int  step = topo==Topology::D8 ? 1 : 2; //Orthogonal D8 directions are odd

  if(dem.empty()){
    throw std::invalid_argument("Tiles must have at least one cell!");
  }
  if(static_cast<uint64_t>(dem.size())>=std::numeric_limits<uint32_t>::max()){
    throw std::invalid_argument("Tiles must have fewer than 2^32 cells!");
  }

  const int width    = dem.width();
  const int height   = dem.height();
  const auto offsets = detail::neighbour_offsets(dem);

  TreeSummary<T> ret;
  ret.size = {width, height};

  //Bit `n-1` is set if the tree links a cell to its neighbour `n`
  links.resize(width, height);
  links.clear_no_data();
  links.set_all(0);
  const auto add_link = [&](const uint32_t cell, const int n){
    links(cell)            |= 1<<(n-1);
    links(cell+offsets[n]) |= 1<<(d8_inverse[n]-1);
  };

  //Divide the cells into groups by linking each to its best neighbour. The groups which
  //contain the ocean or cells of the perimeter come first since they're special: other
  //tiles might provide a better way out of them.
  constexpr uint32_t OCEAN_GROUP = 0;
  constexpr uint32_t UNKNOWN     = std::numeric_limits<uint32_t>::max();
  const uint32_t special_groups  = ret.size.perimeter()+1;
  uint32_t group_count           = special_groups;
  Array2D<uint32_t> groups(width, height, UNKNOWN);

  const auto next_to_nodata = [&](const int x, const int y){
    for(int n=1;n<=nmax;n++)
      if(dem.in_grid(x+dx[n],y+dy[n]) && dem.is_no_data(x+dx[n],y+dy[n])){
        return true;
      }
    return false;
  };

  Array2D<uint8_t> best(width, height, 0);
  #pragma omp parallel for if(dem.size()>100000) //Threads slow small tiles down
  for(int y=0;y<height;y++)
  for(int x=0;x<width;x++){
    const uint32_t c = dem.xy_to_i(x,y);
    if(dem.is_no_data(c) || next_to_nodata(x,y)){
      groups(c) = OCEAN_GROUP;
      continue;
    }
    if(ret.size.on_perimeter(x,y)){
      groups(c) = ret.size.index(x,y)+1;
      continue;
    }
    const auto rank = [&](const int n){
      const uint32_t other = c+offsets[n];
      const bool later     = other>c;
      return EdgeRank<T>{
        std::max(dem(c),dem(other)), detail::edge_slope(dem(c),dem(other),n),
        later ? c : other, static_cast<uint8_t>(later ? n : d8_inverse[n])
      };
    };
    int choice       = 1;
    auto choice_rank = rank(1);
    for(int n=1+step;n<=8;n+=step){
      if(std::max(dem(c),dem(c+offsets[n]))>choice_rank.elevation){
        continue;
      }
      const auto r = rank(n);
      if(r<choice_rank){
        choice      = n;
        choice_rank = r;
      }
    }
    best(c) = choice;
  }

  ret.size.for_perimeter([&](const int x, const int y){
    ret.elevations.push_back(dem(x,y));
    ret.is_nodata.push_back(dem.is_no_data(x,y));
    ret.by_nodata.push_back(!dem.is_no_data(x,y) && groups(x,y)==OCEAN_GROUP);
  });

  std::vector<uint32_t> path;
  for(uint32_t c0=0;c0<static_cast<uint32_t>(dem.size());c0++){
    //Since no two edges are equal, the only possible loops are pairs of cells which have
    //chosen one another
    path.clear();
    uint32_t c = c0;
    while(groups(c)==UNKNOWN){
      path.push_back(c);
      const int n = best(c);
      add_link(c, n);
      c += offsets[n];
      if(best(c)==d8_inverse[n]){
        if(groups(c)==UNKNOWN){
          groups(c) = group_count++;
        }
        break;
      }
    }
    for(const auto p: path)
      groups(p) = groups(c);
  }
  best.resize(1, 1); //Free its memory

  //Merge the groups, starting from the lowest edges
  struct Edge {
    T elevation;
    uint32_t cell;
    uint8_t direction;
  };
  std::vector<Edge> edges;
  for(int y=0;y<height;y++)
  for(int x=0;x<width;x++){
    if(dem.is_no_data(x,y)){
      continue;
    }
    const uint32_t c = dem.xy_to_i(x,y);
    for(int i=0;i<detail::LATER_COUNT<topo>;i++){
      const int n = LATER_NEIGHBOURS[i];
      if(!dem.in_grid(x+d8x[n],y+d8y[n])){
        continue;
      }
      const uint32_t other = c+offsets[n];
      if(!dem.is_no_data(other) && groups(c)!=groups(other)){
        edges.push_back({std::max(dem(c),dem(other)), c, static_cast<uint8_t>(n)});
      }
    }
  }
  const auto slope = [&](const Edge &e){
    return detail::edge_slope(dem(e.cell), dem(e.cell+offsets[e.direction]), e.direction);
  };
  std::sort(edges.begin(), edges.end(), [&](const Edge &a, const Edge &b){
    if(a.elevation!=b.elevation){
      return a.elevation<b.elevation;
    }
    return EdgeRank<T>{a.elevation, slope(a), a.cell, a.direction}<EdgeRank<T>{b.elevation, slope(b), b.cell, b.direction};
  });

  //`linked` tracks which groups are joined by any edge, even if undecided. `certain`
  //disregards undecided edges, so each of its sets has at most one special group:
  //`special` says which.
  DisjointDenseIntSet linked(group_count), certain(group_count);
  std::vector<uint8_t> has_special(group_count, false);
  std::vector<uint32_t> special(group_count, UNKNOWN);
  for(uint32_t g=0;g<special_groups;g++){
    has_special[g] = true;
    special[g]     = g;
  }
  for(const auto &e: edges){
    const auto a  = groups(e.cell);
    const auto b  = groups(e.cell+offsets[e.direction]);
    const auto la = linked.find_set(a);
    const auto lb = linked.find_set(b);
    if(la==lb){
      continue;
    }
    const bool undecided = has_special[la] && has_special[lb];
    const bool either    = has_special[la] || has_special[lb];
    linked.union_set(la, lb);
    has_special[linked.find_set(la)] = either;

    const auto ca = certain.find_set(a);
    const auto cb = certain.find_set(b);
    if(undecided){
      ret.undecided.push_back({special[ca], special[cb], {e.cell, e.direction}, e.elevation, slope(e)});
    } else {
      const auto s = std::min(special[ca], special[cb]);
      certain.union_set(ca, cb);
      special[certain.find_set(ca)] = s;
      add_link(e.cell, e.direction);
    }
  }

  return ret;
}

/**
  @brief Find the part of the drainage tree which links tiles

  @param[in] tiles       Summary of each tile. The tiles are ordered from left to right
                         and then from top to bottom. Empty summaries mark missing
                         tiles, which water can drain into. Tiles in the same row must
                         have the same height. Tiles in the same column must have the
                         same width.
  @param[in] grid_width  Number of tiles in each row

  @return For each tile, its part of the tree, for use by finish_tree()
*/
template<Topology topo, class T>
std::vector<TreeSolution<T>> solve_tree(const std::vector<TreeSummary<T>> &tiles, const int grid_width){
  constexpr int step = topo==Topology::D8 ? 1 : 2; //Orthogonal D8 directions are odd

  std::vector<TileSize> sizes;
  for(const auto &tile: tiles)
    sizes.push_back(tile.size);
  const TileLayout layout(sizes, grid_width);

  //Give each cell of the perimeters an identifier. All of the oceans are the same.
  constexpr uint32_t OCEAN_ID = 0;
  std::vector<uint32_t> first_id(tiles.size());
  uint64_t count = 1;
  for(size_t t=0;t<tiles.size();t++){
    first_id[t] = static_cast<uint32_t>(count);
    count      += tiles[t].size.perimeter();
  }
  if(count>=std::numeric_limits<uint32_t>::max()){
    throw std::invalid_argument("The tiles have too many cells on their perimeters!");
  }
  const auto id = [&](const size_t tile, const uint32_t group){
    return group==0 ? OCEAN_ID : first_id[tile]+(group-1);
  };

  //Where each tile is in the DEM
  std::vector<uint64_t> tile_x(tiles.size(), 0), tile_y(tiles.size(), 0);
  {
    std::vector<uint64_t> widths(grid_width+1, 0), heights(tiles.size()/grid_width+1, 0);
    for(size_t t=0;t<tiles.size();t++){
      widths [t%grid_width+1] = std::max<uint64_t>(widths [t%grid_width+1], sizes[t].width);
      heights[t/grid_width+1] = std::max<uint64_t>(heights[t/grid_width+1], sizes[t].height);
    }
    for(size_t i=1;i<widths.size();i++)  widths[i]  += widths[i-1];
    for(size_t i=1;i<heights.size();i++) heights[i] += heights[i-1];
    for(size_t t=0;t<tiles.size();t++){
      tile_x[t] = widths [t%grid_width];
      tile_y[t] = heights[t/grid_width];
    }
  }
  const auto position = [&](const size_t t, const int64_t x, const int64_t y){
    return ((tile_y[t]+y)<<32) | (tile_x[t]+x);
  };

  std::vector<TreeSolution<T>> ret(tiles.size());
  for(size_t t=0;t<tiles.size();t++){
    ret[t].directions.resize(sizes[t].perimeter(), 0);
    ret[t].next_elevations.resize(sizes[t].perimeter(), 0);
    ret[t].entries.resize(sizes[t].perimeter(), TreeSolution<T>::NOT_ENTERED);
  }

  constexpr uint32_t NOT_WITHIN = std::numeric_limits<uint32_t>::max();
  struct Edge {
    detail::EdgeRank<T> rank;
    uint32_t a;
    uint32_t b;
    uint32_t tile;      //That of `a`
    uint32_t undecided; //Position in the tile's list, or NOT_WITHIN if it's between tiles
  };
  std::vector<Edge> edges;
  std::vector<uint32_t> roots = {OCEAN_ID};
  DisjointDenseIntSet linked(static_cast<uint32_t>(count));

  for(size_t t=0;t<tiles.size();t++){
    const auto &tile = tiles[t];
    for(uint32_t i=0;i<tile.undecided.size();i++){
      const auto &u = tile.undecided[i];
      edges.push_back({
        {u.elevation, u.slope, position(t, u.edge.cell%tile.size.width, u.edge.cell/tile.size.width), u.edge.direction},
        id(t,u.a), id(t,u.b), static_cast<uint32_t>(t), i
      });
    }

    tile.size.for_perimeter([&](const int x, const int y){
      const auto i = tile.size.index(x,y);
      if(tile.is_nodata[i]){
        return;
      }

      bool by_ocean = tile.by_nodata[i];
      for(int n=1;n<=8;n+=step){
        const int nx = x+d8x[n];
        const int ny = y+d8y[n];
        if(0<=nx && nx<tile.size.width && 0<=ny && ny<tile.size.height){
          continue;
        }
        const auto other = layout.outside(t, nx, ny);
        const auto oi    = other ? sizes[other->tile].index(other->x, other->y) : 0;
        if(!other || tiles[other->tile].is_nodata[oi]){
          by_ocean = true;
          continue;
        }
        const auto &later = detail::LATER_NEIGHBOURS;
        if(std::find(later.begin(), later.end(), n)==later.end()){
          continue; //The other tile will add this edge
        }
        const auto oz = tiles[other->tile].elevations[oi];
        edges.push_back({
          {std::max(tile.elevations[i],oz), detail::edge_slope(tile.elevations[i],oz,n), position(t,x,y), static_cast<uint8_t>(n)},
          id(t,i+1), id(other->tile,oi+1), static_cast<uint32_t>(t), NOT_WITHIN
        });
      }

      //No edge from this cell is lower than the one to the ocean
      if(by_ocean){
        ret[t].directions[i] = drain::OCEAN;
        roots.push_back(id(t,i+1));
        linked.union_set(OCEAN_ID, id(t,i+1));
      }
    });
  }

  std::sort(edges.begin(), edges.end(), [](const Edge &a, const Edge &b){ return a.rank<b.rank; });
  edges.erase(std::remove_if(edges.begin(), edges.end(), [&](const Edge &e){
    if(linked.same_set(e.a, e.b)){
      return true;
    }
    linked.union_set(e.a, e.b);
    return false;
  }), edges.end());

  //Lists of the edges at each vertex
  std::vector<uint32_t> list_start(count+1, 0);
  for(const auto &e: edges){
    list_start[e.a]++;
    list_start[e.b]++;
  }
  for(size_t i=1;i<list_start.size();i++)
    list_start[i] += list_start[i-1];
  std::vector<uint32_t> lists(list_start.back());
  for(uint32_t i=0;i<edges.size();i++){
    lists[--list_start[edges[i].a]] = i;
    lists[--list_start[edges[i].b]] = i;
    if(edges[i].undecided!=NOT_WITHIN){
      const auto t = edges[i].tile;
      ret[t].edges.push_back(tiles[t].undecided[edges[i].undecided].edge);
    }
  }

  //Starting from the ocean, point everything towards it
  const auto locate = [&](const uint32_t v){
    const size_t t = std::upper_bound(first_id.begin(), first_id.end(), v)-first_id.begin()-1;
    return std::make_pair(t, v-first_id[t]);
  };
  std::vector<uint8_t> visited(count, false);
  for(const auto r: roots)
    visited[r] = true;
  while(!roots.empty()){
    const auto u = roots.back();
    roots.pop_back();
    for(auto i=list_start[u];i<list_start[u+1];i++){
      const auto &e = edges[lists[i]];
      const auto v  = e.a==u ? e.b : e.a;
      if(visited[v]){
        continue;
      }
      visited[v] = true;
      roots.push_back(v);
      if(e.undecided!=NOT_WITHIN){
        continue;
      }
      const auto [ut, ui] = locate(u);
      const auto [vt, vi] = locate(v);
      const auto uz       = tiles[ut].elevations[ui];
      ret[vt].directions[vi]      = e.a==v ? e.rank.direction : d8_inverse[e.rank.direction];
      ret[vt].next_elevations[vi] = uz;
      ret[ut].entries[ui]         = std::max<uint8_t>(
        ret[ut].entries[ui],
        tiles[vt].elevations[vi]>uz ? TreeSolution<T>::DOWNWARD : TreeSolution<T>::UPWARD
      );
    }
  }

  return ret;
}

/**
  @brief Point each cell of a tile along the drainage tree

  @param[in]     dem       The tile's elevations
  @param[in,out] tree      Links from summarize_tree(). These are replaced by the directions
                           described at tiled::drain.
  @param[in]     solution  This tile's solution from solve_tree()
*/
template<Topology topo, class T>
void finish_tree(const Array2D<T> &dem, Array2D<uint8_t> &tree, const TreeSolution<T> &solution){
  constexpr int step = topo==Topology::D8 ? 1 : 2; //Orthogonal D8 directions are odd

  const TileSize size{dem.width(), dem.height()};
  const auto offsets = detail::neighbour_offsets(dem);

  for(const auto &e: solution.edges){
    tree(e.cell)                      |= 1<<(e.direction-1);
    tree(e.cell+offsets[e.direction]) |= 1<<(d8_inverse[e.direction]-1);
  }

  //Cells are replaced when they're visited. Links to visited cells are removed first, so
  //what remains of a cell's links leads away from the ocean.
  std::vector<std::pair<uint32_t,uint8_t>> open; //Cells and what will replace them
  const auto visit_all = [&]{
    while(!open.empty()){
      const auto [c, value] = open.back();
      open.pop_back();
      const uint8_t links = tree(c);
      tree(c) = value;
      for(int n=1;n<=8;n++){
        if(!(links & (1<<(n-1)))){
          continue;
        }
        const uint32_t other = c+offsets[n];
        const int back       = d8_inverse[n];
        tree(other) &= ~(1<<(back-1));
        open.emplace_back(other, back | (dem(c)>=dem(other) ? drain::RISES : 0));
      }
    }
  };

  //These can't be linked to one another, since that'd make a loop
  size.for_perimeter([&](const int x, const int y){
    const auto i = size.index(x,y);
    const auto n = solution.directions.at(i);
    if(n==0){
      return;
    }
    if(n==drain::OCEAN){
      open.emplace_back(dem.xy_to_i(x,y), n);
    } else {
      open.emplace_back(dem.xy_to_i(x,y), n | drain::EXITS | (solution.next_elevations.at(i)>=dem(x,y) ? drain::RISES : 0));
    }
    visit_all();
  });

  for(int y=1;y<dem.height()-1;y++)
  for(int x=1;x<dem.width()-1;x++){
    const uint32_t c = dem.xy_to_i(x,y);
    if(dem.is_no_data(c)){
      continue;
    }
    bool by_nodata = false;
    for(int n=1;n<=8 && !by_nodata;n+=step)
      by_nodata = dem.is_no_data(c+offsets[n]);
    if(by_nodata){
      open.emplace_back(c, drain::OCEAN);
      visit_all();
    }
  }
}

}
