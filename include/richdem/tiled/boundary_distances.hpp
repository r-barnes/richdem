/**
  @file
  @brief Exact geodesic distances between all the boundary cells of a region of
         a D8 grid, computed quickly and stored compactly.

  Tiled flat resolution needs to know, for each tile, how far apart every pair
  of perimeter cells is when one may only walk through the tile's flat cells.
  For P perimeter cells and N cells in the tile the obvious approach takes
  O(P*N) time (a breadth-first search per perimeter cell) and O(P^2) space. Two
  observations make this much cheaper.

  1. **The matrix is compressible.** Join each cell to its four corners with edges
     of length 1/2. Cells which share a corner are D8 neighbours, and vice versa,
     so this planar graph has the same distances as the D8 grid. The perimeter
     cells all lie on its outer face. If `i-1,i,j,k` are in cyclic order around
     that face then a shortest path `i-1 -> j` crosses a shortest path `i -> k`,
     from which it follows that `D(i,j)-D(i-1,j)` is monotone as `j` travels
     around the face from `i` to `i-1`. The difference is bounded by `D(i-1,i)`,
     which is 1 for adjacent cells, so it takes only the values -1,0,1, in that
     order: two breakpoints describe a whole row. We therefore store only the
     nonzero second differences of `D`. There are O(P) of them if the region's
     successive perimeter cells are adjacent. If they aren't, because something
     interrupts the region at the perimeter, row `i` can have as many as
     O(min(P, D(i-1,i))). The total is then bounded by O(P^2) and by O(length of
     the region's outline), which can be longer than the tile's perimeter, but not
     by O(P).

  2. **Neighbouring sources have similar shortest path trees.** We do a single
     breadth-first search and then move its source around the outer face, updating
     the tree as we go. See OuterFaceSweep. This gives the second differences
     directly, without calculating every distance.

  The sweep needs about 16 bytes per cell of the tile. Rectangular regions, such as
  tiles of open ocean, are special-cased. They don't need the sweep, but do take
  O(P^2) time.
*/
#pragma once

#include <richdem/common/constants.hpp>
#include <richdem/tiled/layout.hpp>

#include <algorithm>
#include <cstdint>
#include <cstdlib>
#include <limits>
#include <stdexcept>
#include <utility>
#include <vector>

namespace richdem::tiled {

/**
  @brief Visit the perimeter cells of a tile clockwise from the top-left

  TileSize::for_perimeter() visits the same cells in a different order. Here, we need
  each cell to be next to the one before it.

  @param[in] size  Dimensions of the tile
  @param[in] f     `f(x, y, side)` is called once per cell. `side` is one of D8_NORTH,
                   D8_EAST, D8_SOUTH, or D8_WEST and names a side the cell is on.
*/
template<class F>
void for_perimeter_clockwise(const TileSize &size, F f){
  if(size.empty()){
    return;
  }
  for(int x=0;x<size.width;x++)
    f(x, 0, D8_NORTH);
  for(int y=1;y<size.height;y++)
    f(size.width-1, y, D8_EAST);
  if(size.height>1){
    for(int x=size.width-2;x>=0;x--)
      f(x, size.height-1, D8_SOUTH);
  }
  if(size.width>1){
    for(int y=size.height-2;y>=1;y--)
      f(0, y, D8_WEST);
  }
}



///@brief Square matrix of distances stored as its nonzero second differences
///
///`D(i,j)` is the sum of all entries whose row is `<=i` and column is `<=j`.
struct CompactDistanceMatrix {
  struct Entry {
    int32_t col;
    int32_t val;

    template<class Archive>
    void serialize(Archive &ar){ ar(col, val); }
  };

  std::vector<uint32_t> row_end;  ///< entries[row_end[i-1],row_end[i]) are in row i
  std::vector<Entry>    entries;

  int size() const { return row_end.size(); }

  template<class Archive>
  void serialize(Archive &ar){ ar(row_end, entries); }

  ///Append a row. `prev` must be the previous row (zeros for the first row).
  void push_row(const std::vector<int32_t> &row, const std::vector<int32_t> &prev){
    int32_t last = 0;
    for(size_t j=0;j<row.size();j++){
      const int32_t d = row[j]-prev[j];
      if(d!=last){
        entries.push_back({static_cast<int32_t>(j), d-last});
      }
      last = d;
    }
    row_end.push_back(entries.size());
  }

  ///Recover row `i`. Takes O(P + entries), which is O(P) for typical regions.
  void get_row(const int i, std::vector<int32_t> &row) const {
    row.assign(size(), 0);
    for(uint32_t e=0;e<row_end[i];e++)
      row[entries[e].col] += entries[e].val;
    for(size_t j=1;j<row.size();j++)
      row[j] += row[j-1];
  }
};



///@brief Distances between the perimeter cells of one connected region
struct RegionDistances {
  std::vector<uint32_t> terminals; ///< TileSize::index() of the region's perimeter cells, in order around it
  CompactDistanceMatrix dist;      ///< Distances between `terminals`

  template<class Archive>
  void serialize(Archive &ar){ ar(terminals, dist); }
};

namespace boundary_distances_detail {

struct Rectangle {
  int64_t min_x, min_y, max_x, max_y;
};

///Distances for a region which is a rectangle, so there's nothing to walk around
inline RegionDistances rectangle_distances(const TileSize &size, const Rectangle &bounds){
  RegionDistances ret;
  std::vector<std::pair<int,int>> terminals;
  for_perimeter_clockwise(size, [&](const int x, const int y, int){
    if(bounds.min_x<=x && x<=bounds.max_x && bounds.min_y<=y && y<=bounds.max_y){
      ret.terminals.push_back(size.index(x,y));
      terminals.emplace_back(x,y);
    }
  });
  std::vector<int32_t> row(terminals.size()), prev(terminals.size(), 0);
  for(const auto &[ax, ay]: terminals){
    for(size_t j=0;j<terminals.size();j++)
      row[j] = std::max(std::abs(ax-terminals[j].first), std::abs(ay-terminals[j].second));
    ret.dist.push_row(row, prev);
    std::swap(row, prev);
  }
  return ret;
}

/**
  @brief Finds distances between cells on the outer faces of regions

  This is the algorithm of Eisenstat and Klein (2013) "Linear-time algorithms for max flow
  and multiple-source shortest paths in unit-weight planar graphs". See also chapter 5 of
  Eisenstat's thesis, "Toward practical planar graph algorithms".

  The graph has a vertex for each cell and each corner of a cell. Cells are joined to their
  corners by edges of unit length, so distances here are twice those of the D8 grid.

  A _dart_ is an edge with a direction. The _slack_ of a dart from `u` to `v` is
  `1+dist(u)-dist(v)`; it's zero if a shortest path can use the dart. We hold a tree of
  shortest paths. The edges which aren't part of it form a tree which joins the faces of the
  graph. To move the source along a dart, we reduce the distances of the vertices which are
  on the far side of it. This changes the slacks of only those darts which cross between the
  two sides, which form a path in the tree of faces. When a slack reaches zero, a dart
  replaces another in the tree of shortest paths and we continue.

  The sum of `1-slack` along a walk is the difference between the distances of its ends.
  Walking around the outer face, we divide the darts into the _gaps_ between successive
  terminals. Tracking the sums of the gaps gives the differences between the elements of a
  row of the matrix, and the changes in the sums give the second differences.
*/
class OuterFaceSweep {
 private:
  using Vertex = int64_t;
  using Dart   = int64_t;

  static constexpr uint8_t NO_PARENT = 4;
  static constexpr int8_t  UNVISITED = -1;

  //Bits of `exits`
  static constexpr uint8_t ALL_EXITS       = 15;
  static constexpr uint8_t IS_TERMINAL     = 16;
  static constexpr int     DIRECTION_SHIFT = 5;

  //Everything is padded by a cell on each side. Vertices are numbered so that all of the
  //cells come before all of the corners. Vertex `v` has darts `4*v` to `4*v+3`, which go
  //to the NE, SE, SW, and NW.
  const TileSize size;
  const int64_t  stride;
  const int64_t  cells;
  const int64_t  vertices;
  const int64_t  corner[4];             ///< Offset from a cell to each of its corners
  const int64_t  side_offset[4];

  std::vector<uint8_t> exits;           ///< Which of a vertex's darts exist, and see gap()
  std::vector<uint8_t> parent;          ///< Direction to the next vertex towards the source
  std::vector<int8_t>  dist;            ///< From the source, modulo 4. Only used at first.
  std::vector<uint8_t> slacks;          ///< Two bits for each of a vertex's darts

  //There's an element for each side of each cell. Faces are represented by one of their
  //sides. There's an extra element for the outer face of the region that's being swept.
  //  >=0             The side represents a face. This is the dart from the face's parent in
  //                  the tree of faces: the parent is to the right and the face to the left.
  //  UNLABELLED      Only used at first
  //  NO_PARENT_FACE  The side represents a face which is the root or isn't in the tree yet
  //  up to -3        The side belongs to the face represented by side -3-x
  //  then            The side is on the outer face and is in gap -3-vertices-x
  std::vector<int32_t> faces;
  static constexpr int32_t UNLABELLED     = -1;
  static constexpr int32_t NO_PARENT_FACE = -2;

  static int opposite(const int direction){ return direction^2; }
  static Vertex tail(const Dart a){ return a/4; }
  Vertex head(const Dart a) const {
    const auto v = a/4;
    const auto d = a%4;
    return v<cells ? v+corner[d] : v-corner[opposite(d)];
  }
  Dart reverse(const Dart a) const { return 4*head(a)+opposite(a%4); }

  bool has_exit(const Vertex v, const int d) const { return (exits[v]>>d)&1; }

  int slack(const Dart a) const { return (slacks[a/4]>>(2*(a%4)))&3; }
  void change_slack(const Dart a, const int by){ slacks[a/4] += by*(1<<(2*(a%4))); }

  ///Each dart runs along two of the sides of its cell. This numbers the one to its right.
  int64_t side(const Dart a) const {
    const auto v = a/4;
    const auto d = a%4;
    return v<cells ? v+side_offset[d] : head(a)+side_offset[(d+1)%4];
  }

  ///Side which represents the face to the right of a dart
  int64_t right_face(const Dart a) const {
    const auto s = side(a);
    if(faces[s]<=-3-vertices){
      return vertices; //The extra element
    }
    return faces[s]<=-3 ? -3-faces[s] : s;
  }

  ///Next dart when walking around the face to the right
  Dart next(const Dart a) const {
    const auto v = head(a);
    const int  d = a%4;
    for(int k=0;k<4;k++){
      const int e = (d+5-k)%4;
      if(has_exit(v,e)){
        return 4*v+e;
      }
    }
    throw std::logic_error("A dart leads to a vertex without exits!");
  }

  ///Gap which a dart of the outer face is in, if there are `gap_count`
  int gap(const Dart a, const int gap_count) const {
    const int ret = -3-vertices-faces[side(a)];
    //Each side has a dart which enters its cell and then one which leaves it. Gaps begin
    //where a dart leaves a terminal, so the one which entered it is in the previous gap.
    if(a/4>=cells){
      const auto bits = exits[head(a)];
      if((bits&IS_TERMINAL) && (bits>>DIRECTION_SHIFT)==(a+1)%4){
        return ret==0 ? gap_count-1 : ret-1;
      }
    }
    return ret;
  }

  Vertex cell(const int x, const int y) const { return (y+1)*stride+(x+1); }
  int64_t x_of(const Vertex v) const { return v%stride-1; }
  int64_t y_of(const Vertex v) const { return v/stride-1; }

  ///Join the faces of a region using the edges which aren't in the tree of shortest paths.
  ///`start` has the outer face to its right.
  void join_faces(const Dart start){
    //Walk around the tree of faces as it's built. There isn't a queue.
    const auto outer = right_face(start);
    auto a = start;
    do {
      const auto r       = reverse(a);
      const auto f       = right_face(r);
      const bool in_tree = parent[head(a)]==opposite(a%4) || parent[tail(a)]==a%4;
      if(f!=outer && faces[f]==NO_PARENT_FACE && !in_tree){
        faces[f] = a;
        a        = next(r);
      } else if(right_face(a)!=outer && faces[right_face(a)]==r){
        a = next(r); //Finished with this face, so return to its parent
      } else {
        a = next(a);
      }
    } while(a!=start);
  }

 public:
  explicit OuterFaceSweep(const TileSize &size0) :
    size(size0),
    stride(static_cast<int64_t>(size0.width)+2),
    cells(stride*(static_cast<int64_t>(size0.height)+2)),
    vertices(2*cells),
    corner{cells-stride, cells, cells-1, cells-stride-1},
    side_offset{0, cells, -1, cells-stride}
  {
    //Darts are stored using 32 bits
    if(4*vertices-1>std::numeric_limits<int32_t>::max()){
      throw std::runtime_error("Tile is too large to resolve its flats. Use smaller tiles.");
    }
    exits .assign(vertices, 0);
    parent.assign(vertices, NO_PARENT);
    dist  .assign(vertices, UNVISITED);
  }

  void add_cell(const int x, const int y){
    const auto v = cell(x,y);
    exits[v]     = ALL_EXITS;
    for(int d=0;d<4;d++)
      exits[v+corner[d]] |= 1<<opposite(d);
  }

  bool visited(const int x, const int y) const { return dist[cell(x,y)]!=UNVISITED; }

  ///@brief Find the tree of shortest paths from a cell. Do this for one cell of each region.
  ///@return The region's bounds, and whether it fills them
  std::pair<Rectangle,bool> find_region(const int x0, const int y0){
    Rectangle bounds{x0, y0, x0, y0};
    int64_t   area = 0;
    //Hold only the edge of the search, since a region can cover the whole tile
    std::vector<Vertex> current = {cell(x0,y0)}, upcoming;
    dist[current[0]] = 0;
    for(int d=1;!current.empty();d=(d+1)%4){
      for(const auto v: current){
        if(v<cells){
          bounds.min_x = std::min(bounds.min_x, x_of(v));
          bounds.max_x = std::max(bounds.max_x, x_of(v));
          bounds.min_y = std::min(bounds.min_y, y_of(v));
          bounds.max_y = std::max(bounds.max_y, y_of(v));
          area++;
        }
        for(int e=0;e<4;e++){
          if(!has_exit(v,e)){
            continue;
          }
          const auto u = head(4*v+e);
          if(dist[u]==UNVISITED){
            dist  [u] = d;
            parent[u] = opposite(e);
            upcoming.push_back(u);
          }
        }
      }
      current.swap(upcoming);
      upcoming.clear();
    }
    const auto width  = static_cast<int64_t>(bounds.max_x)-bounds.min_x+1;
    const auto height = static_cast<int64_t>(bounds.max_y)-bounds.min_y+1;
    return {bounds, area==width*height};
  }

  ///Prepare to sweep. Call this once, after finding all of the regions.
  void find_faces(){
    slacks.assign(vertices, 0);
    faces .assign(vertices+1, UNLABELLED);
    for(Vertex v=0;v<vertices;v++){
      if(dist[v]==UNVISITED){
        continue; //The region doesn't touch the perimeter
      }
      for(int d=0;d<4;d++){
        const Dart a = 4*v+d;
        if(!has_exit(v,d)){
          continue;
        }
        //The distances differ by one, so knowing them modulo 4 is enough
        change_slack(a, (5+dist[v]-dist[head(a)])%4);
        const auto s = side(a);
        if(faces[s]!=UNLABELLED){
          continue;
        }
        auto b = a;
        do {
          faces[side(b)] = -3-s;
          b              = next(b);
        } while(b!=a);
        faces[s] = NO_PARENT_FACE;
      }
    }
    std::vector<int8_t>().swap(dist);
  }

  /**
    @brief Find the distances between all of a region's perimeter cells

    @param[in] x0,y0    The cell that was given to find_region()
    @param[in] on_side  A side of the tile which the cell is on: D8_NORTH, &c

    @return The perimeter cells and their distances. Can be called once for each region.
  */
  RegionDistances sweep(const int x0, const int y0, const int on_side){
    //The outer face is to the right of this
    const int  leave = on_side==D8_NORTH ? 3 : (on_side==D8_EAST ? 0 : (on_side==D8_SOUTH ? 1 : 2));
    const Dart start = 4*cell(x0,y0)+leave;
    join_faces(start);

    //Walk around the outer face to find the terminals and gaps
    RegionDistances ret;
    std::vector<Vertex>  terminals;
    //The first row and, since the matrix is symmetric, the first column. Element `j` is
    //twice `D(0,j+1)-D(0,j)`.
    std::vector<int32_t> first;
    auto a = start;
    do {
      const auto v = tail(a);
      if(v<cells){
        if(size.on_perimeter(x_of(v),y_of(v)) && !(exits[v]&IS_TERMINAL)){
          exits[v] |= IS_TERMINAL | ((a%4)<<DIRECTION_SHIFT);
          terminals.push_back(v);
          ret.terminals.push_back(size.index(x_of(v),y_of(v)));
          first.push_back(0);
        }
        faces[side(a)] = -3-vertices-(static_cast<int64_t>(terminals.size())-1);
      }
      first.back() += 1-slack(a);
      a = next(a);
    } while(a!=start);

    const int  P     = terminals.size();
    const auto outer = vertices; //Every side of the outer face now leads to this
    faces[outer]     = NO_PARENT_FACE;

    auto &entries = ret.dist.entries;
    for(int j=1;j<P;j++)
      if(first[j-1]!=0){
        entries.push_back({j, first[j-1]/2});
      }
    ret.dist.row_end.push_back(entries.size());

    std::vector<int32_t> change(P, 0); //In the sum of each gap since the last terminal
    std::vector<int32_t> changed;      //Gaps which might have changed. Can have repeats.
    const auto change_gap = [&](const Dart dart, const int by){
      const auto g = gap(dart, P);
      if(change[g]==0){
        changed.push_back(g);
      }
      change[g] += by;
    };

    //Root of the tree of faces. While moving the source, this is the face that we've got to.
    auto root = outer;
    //Make face `f` the root's replacement by reversing the path between them. `from_parent`
    //joins it to its new parent.
    const auto reroot = [&](int64_t from_parent, int64_t f){
      while(true){
        const auto old = faces[f];
        faces[f]       = from_parent;
        if(f==root){
          break;
        }
        from_parent = reverse(old);
        f           = right_face(old);
      }
    };
    //Reduce the slack of the dart that joins the root to its parent, and go to the parent
    const auto tighten = [&](){
      const Dart d = faces[root];
      const auto r = reverse(d);
      root         = right_face(d);
      if(root==outer){
        change_gap(d, 1);
      }
      if(right_face(r)==outer){
        change_gap(r, -1);
      }
      change_slack(d, -1);
      change_slack(r,  1);
    };

    for(int i=1;i<P;a=next(a)){
      //Move the source to the head of `a`. Vertices between there and the old source need
      //new parents.
      auto    v         = head(a);
      uint8_t to_parent = NO_PARENT;
      while(true){
        const auto old = parent[v];
        parent[v]      = to_parent;
        if(old==NO_PARENT){
          break;
        }
        //The edge between `v` and its old parent leaves the tree, so it joins faces instead
        const Dart up = 4*v+old;
        reroot(up, right_face(reverse(up)));
        while(slack(faces[root])!=0)
          tighten();
        //This edge replaces it
        const Dart d = faces[root];
        v            = head(d);
        to_parent    = opposite(d%4);
      }
      reroot(NO_PARENT_FACE, outer);
      while(root!=outer)
        tighten();

      if(head(a)!=terminals[i]){
        continue;
      }
      //Gap `j` is the difference between columns `j` and `j+1`. The last gap leads back to
      //column 0, for which we use the first row instead.
      if(first[i-1]!=0){
        entries.push_back({0, first[i-1]/2});
      }
      std::sort(changed.begin(), changed.end());
      for(const auto g: changed){
        if(change[g]!=0 && g+1<P){
          entries.push_back({g+1, change[g]/2});
        }
        change[g] = 0;
      }
      changed.clear();
      ret.dist.row_end.push_back(entries.size());
      i++;
    }
    return ret;
  }
};

}



/**
  @brief Finds the distances between all perimeter cells of each region

  A region is a maximal D8-connected set of cells for which `inside(x,y)` is
  true. A distance is the number of D8 steps in the shortest path which stays
  inside the region.

  @param[in]  size      Dimensions of the block of cells. May be empty.
  @param[in]  inside    `inside(x,y)` is true if cell (x,y) may be walked on.
                        Only called for cells in the block.

  @return One entry per region which touches the perimeter of the block.

  Throws std::runtime_error if the block is larger than about 16384x16384, unless all of it
  is inside or none of its perimeter is.
*/
template<class F>
std::vector<RegionDistances> boundary_distances(const TileSize &size, F inside){
  std::vector<RegionDistances> ret;

  bool any = false;
  size.for_perimeter([&](const int x, const int y){ any = any || inside(x,y); });
  if(!any){
    return ret;
  }

  //There's no need to search for a rectangle which covers everything
  bool all = true;
  for(int y=0;y<size.height && all;y++)
  for(int x=0;x<size.width && all;x++)
    all = inside(x,y);
  if(all){
    ret.push_back(boundary_distances_detail::rectangle_distances(size, {0, 0, size.width-1, size.height-1}));
    return ret;
  }

  boundary_distances_detail::OuterFaceSweep sweep(size);
  for(int y=0;y<size.height;y++)
  for(int x=0;x<size.width;x++)
    if(inside(x,y)){
      sweep.add_cell(x,y);
    }

  struct Source {
    int x, y, side;
  };
  std::vector<Source> sources; //One for each region which isn't a rectangle
  for_perimeter_clockwise(size, [&](const int x0, const int y0, const int side){
    if(!inside(x0,y0) || sweep.visited(x0,y0)){
      return;
    }
    const auto found  = sweep.find_region(x0,y0);
    const auto bounds = found.first;
    if(!found.second){
      sources.push_back({x0, y0, side});
      return;
    }

    ret.push_back(boundary_distances_detail::rectangle_distances(size, bounds));
  });

  if(!sources.empty()){
    sweep.find_faces();
    for(const auto &source: sources)
      ret.push_back(sweep.sweep(source.x, source.y, source.side));
  }

  return ret;
}

}
