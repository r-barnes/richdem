/**
  @file
  @brief Exact geodesic distances between all the boundary cells of a region of
         a D8 grid, computed quickly and stored compactly.

  Tiled flat resolution needs to know, for each tile, how far apart every pair
  of perimeter cells is when one may only walk through the tile's flat cells.
  For P perimeter cells and N cells in the tile the obvious approach takes
  O(P*N) time (a breadth-first search per perimeter cell) and O(P^2) space. Two
  observations make this much cheaper.

  1. **The matrix is compressible.** A D8 grid behaves like a planar graph: where
     the two diagonals of a 2x2 block cross, all four cells are present and
     mutually adjacent, so the crossing can be replaced by a vertex at the
     block's center joined to each cell by an edge of length 1/2. The perimeter
     cells all lie on the outer face of this graph. If `i-1,i,j,k` are in cyclic
     order around the perimeter then a shortest path `i-1 -> j` crosses a
     shortest path `i -> k`, from which it follows that `D(i,j)-D(i-1,j)` is
     monotone as `j` travels around the perimeter from `i` to `i-1`. The
     difference is bounded by `D(i-1,i)`, which is 1 for adjacent cells, so it
     takes only the values -1,0,1, in that order: two breakpoints describe a
     whole row. We therefore store only the nonzero second differences of `D`.
     There are O(P) of them if the region's successive perimeter cells are
     adjacent. If they aren't, because something interrupts the region at the
     perimeter, row `i` can have as many as O(min(P, D(i-1,i))). The total is then
     bounded by O(P^2) and by O(length of the region's outline), which can be
     longer than the tile's perimeter, but not by O(P).

  2. **The searches share almost all their work.** We compute the rows by
     divide-and-conquer on the sources, in the manner of Das, Kipouridis, Probst
     Gutenberg, and Wulff-Nilsen (2022) "A Simple Algorithm for Multiple-Source
     Shortest Paths in Planar Digraphs". Given distances from sources `a` and
     `b`, a vertex `v` which is reached through the same edge `u->v` from both
     is also reached through it from every source between `a` and `b`, unless
     `v` is on the side of the paths `a->u`, `b->u` which faces those sources.
     Such a `v` is merged into `u` before recursing, so the graphs shrink as the
     range of sources does. In practice a level of the recursion costs about as
     much as a few searches of the region and there are only log2(P) levels.

  This compresses the space needed to store the distances, not the time needed to
  find them: every one of the P^2 distances is still calculated, a row at a time,
  before being compressed. The time is therefore O(P^2) plus that of the recursion
  above, for which we have measurements but no useful bound. P^2 is at most 16
  times the number of cells in a square tile, but is worse for elongated ones.

  The other price is memory: up to about 650 bytes per cell of the largest region
  being processed. Rectangular regions, such as tiles of open ocean, are
  special-cased. They need neither the recursion nor the memory, but still take
  O(P^2) time.
*/
#pragma once

#include <richdem/common/constants.hpp>
#include <richdem/common/radix_heap.hpp>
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



namespace boundary_distances_detail {

constexpr int32_t INF = std::numeric_limits<int32_t>::max();

///One end of a directed edge, as seen from one of the vertices it joins
struct HalfEdge {
  int32_t other;   ///< Vertex at the other end, or -1 for an outside marker
  int32_t weight;  ///< >0: edge leaves this vertex. <0: edge enters. 0: marker
  int32_t twin;    ///< Index of the other end's HalfEdge
};

///Plane directed graph. The half-edges of each vertex are in clockwise order.
///A vertex which is a source holds a marker showing where the outer face is.
struct PlaneGraph {
  std::vector<int32_t>  start = {0};
  std::vector<HalfEdge> adj;
  std::vector<int32_t>  source;   ///< Source index of the vertex, or -1

  int size() const { return source.size(); }
  void close_vertex(const int32_t source_idx){
    source.push_back(source_idx);
    start.push_back(adj.size());
  }
};

///Where each target has ended up following contractions
struct Target {
  int32_t vertex;
  int32_t offset;
};

struct Problem {
  PlaneGraph           graph;
  std::vector<Target>  targets;
  std::vector<int32_t> dist_a;  ///< Distances from first source; non-decreasing
  std::vector<int32_t> dist_b;  ///< Distances from last source
};

///Dijkstra's algorithm. `order` lists the vertices by increasing distance.
inline void shortest_paths(
  const PlaneGraph     &g,
  const int32_t         from,
  std::vector<int32_t> &dist,
  std::vector<int32_t> &order
){
  dist.assign(g.size(), INF);
  order.clear();
  order.reserve(g.size());

  radix_heap::pair_radix_heap<uint32_t, int32_t> q;
  dist[from] = 0;
  q.push(0, from);
  while(!q.empty()){
    const int32_t d = q.top_key();
    const int32_t c = q.top_value();
    q.pop();
    if(d!=dist[c]){
      continue;
    }
    order.push_back(c);
    for(int32_t p=g.start[c];p<g.start[c+1];p++){
      const auto &h = g.adj[p];
      if(h.weight>0 && d+h.weight<dist[h.other]){
        dist[h.other] = d+h.weight;
        q.push(dist[h.other], h.other);
      }
    }
  }
}

///Is q strictly between a and b, travelling clockwise (up, with wrap) from a?
inline bool strictly_clockwise_between(const int32_t a, const int32_t q, const int32_t b){
  return (a<b) ? (a<q && q<b) : (q>a || q<b);
}

///@brief Shrink a graph while preserving distances from sources `a..b`
///
///@param g       Graph to shrink
///@param targets Vertices to which distances are needed
///@param a,b     First and last source to preserve. Note a<b.
///@param da,db   Distances from sources a and b
///@param order   Vertices in order of increasing `da`
inline Problem contract(
  const PlaneGraph           &g,
  const std::vector<Target>  &targets,
  const int a,
  const int b,
  const std::vector<int32_t> &da,
  const std::vector<int32_t> &db,
  const std::vector<int32_t> &order
){
  const int n = g.size();

  //How are the shortest paths from a and b to this vertex related?
  enum : uint8_t {
    SPLIT,   //They arrive by different edges
    BEYOND,  //They arrive together; vertex is cut off from sources between a & b
    FACING   //They arrive together; vertex faces the sources between a & b
  };
  std::vector<uint8_t> state(n);
  std::vector<int32_t> edge_a(n,-1);       //Half-edge by which a's path arrives
  std::vector<int32_t> edge_b(n,-1);       //Half-edge by which b's path arrives
  std::vector<int32_t> root(n);            //Vertex this one is merged into
  std::vector<int32_t> offset(n,0);        //Distance from that vertex

  for(const auto v: order){
    const bool is_a = g.source[v]==a;
    const bool is_b = g.source[v]==b;
    int indegree = 0;
    int shared   = -1;
    state[v]     = SPLIT;
    for(int32_t p=g.start[v];p<g.start[v+1];p++){
      const auto &h = g.adj[p];
      if(h.weight==0){
        //Paths which start here arrive from outside
        if(is_a){
          edge_a[v] = p;
        }
        if(is_b){
          edge_b[v] = p;
        }
      }
      if(h.weight>=0){
        continue;
      }
      indegree++;
      const auto u       = h.other;
      const bool tight_a = !is_a && da[u]-h.weight==da[v];
      const bool tight_b = !is_b && db[u]-h.weight==db[v];
      if(tight_a && tight_b){
        const bool facing = state[u]==SPLIT
          ? strictly_clockwise_between(edge_a[u], h.twin, edge_b[u])
          : state[u]==FACING;
        shared   = p;
        state[v] = facing ? FACING : BEYOND;
        if(!facing){
          break;
        }
      } else if(tight_a){
        edge_a[v] = p;
      } else if(tight_b){
        edge_b[v] = p;
      }
    }

    root[v] = v;
    if(shared>=0){
      edge_a[v] = edge_b[v] = shared;
      const bool is_source  = a<=g.source[v] && g.source[v]<=b;
      //A vertex with only one way in is always reached that way
      if(state[v]==BEYOND || (indegree==1 && !is_source)){
        root[v]   = root[g.adj[shared].other];
        offset[v] = da[v]-da[root[v]];
      }
    }
  }

  std::vector<uint8_t> important(n,0);
  for(const auto &t: targets)
    important[root[t.vertex]] = 1;

  //Edges into merged vertices are never needed: we already know the best way to
  //reach them. Of several edges joining two merged groups we need the shortest.
  //`keep` is indexed by the half-edge at the head of the edge.
  std::vector<uint8_t> keep(g.adj.size(),0);
  std::vector<int32_t> outdegree(n,0);
  {
    std::vector<int32_t> best(n,-1);
    std::vector<int32_t> seen;
    const auto length = [&](const int32_t p){ return offset[g.adj[p].other]-g.adj[p].weight; };
    for(int v=0;v<n;v++){
      if(root[v]!=v){
        continue;
      }
      seen.clear();
      for(int32_t p=g.start[v];p<g.start[v+1];p++){
        if(g.adj[p].weight>=0){
          continue;
        }
        const auto ru = root[g.adj[p].other];
        if(ru==v){
          continue;
        }
        if(best[ru]==-1){
          best[ru] = p;
          seen.push_back(ru);
        } else if(length(p)<length(best[ru])){
          best[ru] = p;
        }
      }
      for(const auto ru: seen){
        keep[best[ru]] = 1;
        outdegree[ru]++;
        best[ru] = -1;
      }
    }
  }

  //Vertices which lead nowhere and aren't targets can be discarded
  std::vector<uint8_t> discard(n,0);
  {
    std::vector<int32_t> to_check;
    for(int v=0;v<n;v++)
      if(root[v]==v && outdegree[v]==0 && !important[v]){
        to_check.push_back(v);
      }
    while(!to_check.empty()){
      const auto v = to_check.back();
      to_check.pop_back();
      discard[v] = 1;
      for(int32_t p=g.start[v];p<g.start[v+1];p++){
        if(!keep[p]){
          continue;
        }
        keep[p] = 0;
        const auto ru = root[g.adj[p].other];
        if(--outdegree[ru]==0 && !important[ru]){
          to_check.push_back(ru);
        }
      }
    }
  }

  Problem ret;

  //New vertices are numbered by distance from a
  std::vector<int32_t> new_id(n,-1);
  std::vector<int32_t> survivors;
  for(const auto v: order)
    if(root[v]==v && !discard[v]){
      new_id[v] = survivors.size();
      survivors.push_back(v);
      ret.dist_a.push_back(da[v]);
      ret.dist_b.push_back(db[v]);
    }

  ret.targets.reserve(targets.size());
  for(const auto &t: targets)
    ret.targets.push_back({new_id[root[t.vertex]], t.offset+offset[t.vertex]});

  //Walk clockwise around each merged group, emitting the edges that survive.
  //When we meet an edge along which a vertex was merged we make a detour around
  //that vertex.
  struct Position {
    int32_t v, p, remaining;
  };
  std::vector<Position> stack;
  std::vector<int32_t>  new_pos(g.adj.size(),-1);
  auto &ng = ret.graph;
  {
    size_t half_edges = b-a+1;
    for(const auto r: survivors)
      half_edges += 2*static_cast<size_t>(outdegree[r]);
    ng.adj.reserve(half_edges);
    ng.start.reserve(survivors.size()+1);
    ng.source.reserve(survivors.size());
  }
  for(const auto r: survivors){
    stack.push_back({r, g.start[r], g.start[r+1]-g.start[r]});
    while(!stack.empty()){
      auto &pos = stack.back();
      if(pos.remaining==0){
        stack.pop_back();
        continue;
      }
      const auto v = pos.v;
      const auto p = pos.p;
      pos.remaining--;
      if(++pos.p==g.start[v+1]){
        pos.p = g.start[v];
      }

      const auto &h = g.adj[p];
      if(h.weight>0){
        const auto w = h.other;
        if(root[w]!=w){
          if(edge_a[w]==h.twin){
            const auto next = (h.twin+1==g.start[w+1]) ? g.start[w] : h.twin+1;
            stack.push_back({w, next, g.start[w+1]-g.start[w]-1});
          }
        } else if(keep[h.twin]){
          new_pos[p] = ng.adj.size();
          ng.adj.push_back({new_id[w], offset[v]+h.weight, h.twin});
        }
      } else if(v==r && h.weight<0){
        if(keep[p]){
          new_pos[p] = ng.adj.size();
          ng.adj.push_back({new_id[root[h.other]], h.weight-offset[h.other], h.twin});
        }
      } else if(v==r && a<=g.source[r] && g.source[r]<=b){
        ng.adj.push_back({-1, 0, -1});
      }
    }
    ng.close_vertex(g.source[r]);
  }
  for(auto &h: ng.adj)
    if(h.weight!=0){
      h.twin = new_pos[h.twin];
    }

  return ret;
}

///Calls `emit(targets, dist)` for sources `a` to `b-1`, in order
template<class F>
void solve(Problem prob, const int a, const int b, F &emit){
  if(b-a==1){
    emit(prob.targets, prob.dist_a);
    return;
  }

  const int m = a+(b-a)/2;
  Problem second;
  {
    std::vector<int32_t> dist_m, order_m;
    shortest_paths(prob.graph, prob.targets[m].vertex, dist_m, order_m);
    second = contract(prob.graph, prob.targets, m, b, dist_m, prob.dist_b, order_m);

    //Vertices are already ordered by distance from a
    std::vector<int32_t> order_a(prob.graph.size());
    for(size_t i=0;i<order_a.size();i++)
      order_a[i] = i;
    prob = contract(prob.graph, prob.targets, a, m, prob.dist_a, dist_m, order_a);
  }
  solve(std::move(prob),   a, m, emit);
  solve(std::move(second), m, b, emit);
}

}



///@brief Distances between the perimeter cells of one connected region
struct RegionDistances {
  std::vector<uint32_t> terminals; ///< TileSize::index() of the region's perimeter cells, clockwise
  CompactDistanceMatrix dist;      ///< Distances between `terminals`

  template<class Archive>
  void serialize(Archive &ar){ ar(terminals, dist); }
};

/**
  @brief Finds the distances between all perimeter cells of each region

  A region is a maximal D8-connected set of cells for which `inside(x,y)` is
  true. A distance is the number of D8 steps in the shortest path which stays
  inside the region.

  @param[in]  size      Dimensions of the block of cells. May be empty.
  @param[in]  inside    `inside(x,y)` is true if cell (x,y) may be walked on.
                        Only called for cells in the block.

  @return One entry per region which touches the perimeter of the block.
*/
template<class F>
std::vector<RegionDistances> boundary_distances(const TileSize &size, F inside){
  using namespace boundary_distances_detail;

  //Clockwise from north
  static constexpr int cwx[8] = { 0, 1, 1, 1, 0,-1,-1,-1};
  static constexpr int cwy[8] = {-1,-1, 0, 1, 1, 1, 0,-1};

  std::vector<RegionDistances> ret;
  if(size.empty()){
    return ret;
  }
  const int width  = size.width;
  const int height = size.height;

  const auto to_index = [&](const int x, const int y){ return static_cast<size_t>(y)*width+x; };
  const auto ok    = [&](const int x, const int y){
    return 0<=x && 0<=y && x<width && y<height && inside(x,y);
  };

  std::vector<int32_t> vertex(static_cast<size_t>(width)*height,-1);  //Vertex id of a cell
  std::vector<int32_t> center;                                       //Vertex id of the 2x2 block whose top-left is this cell

  std::vector<std::pair<int,int>> cells;
  for_perimeter_clockwise(size, [&](const int x0, const int y0, int){
    if(!inside(x0,y0) || vertex[to_index(x0,y0)]!=-1){
      return;
    }

    //Find the cells of the region
    cells.assign(1,{x0,y0});
    vertex[to_index(x0,y0)] = 0;
    int minx=x0, maxx=x0, miny=y0, maxy=y0;
    for(size_t i=0;i<cells.size();i++){
      const auto [x,y] = cells[i];
      minx = std::min(minx,x); maxx = std::max(maxx,x);
      miny = std::min(miny,y); maxy = std::max(maxy,y);
      for(int n=0;n<8;n++){
        const int nx = x+cwx[n];
        const int ny = y+cwy[n];
        if(ok(nx,ny) && vertex[to_index(nx,ny)]==-1){
          vertex[to_index(nx,ny)] = cells.size();
          cells.emplace_back(nx,ny);
        }
      }
    }

    RegionDistances region;
    std::vector<std::pair<int,int>> txy;          //Coordinates of terminals
    std::vector<int32_t> source_of(cells.size(),-1);
    std::vector<int8_t>  marker_of(cells.size(),-1);
    for_perimeter_clockwise(size, [&](const int x, const int y, const int side){
      const auto v = vertex[to_index(x,y)];
      if(v>=0 && static_cast<size_t>(v)<cells.size() && cells[v]==std::make_pair(x,y)){
        source_of[v] = region.terminals.size();
        marker_of[v] = (side==D8_NORTH) ? 0 : (side==D8_EAST) ? 2 : (side==D8_SOUTH) ? 4 : 6;
        region.terminals.push_back(size.index(x,y));
        txy.emplace_back(x,y);
      }
    });

    const int P = region.terminals.size();
    std::vector<int32_t> row(P), prev(P,0);

    if(cells.size()==static_cast<size_t>(maxx-minx+1)*(maxy-miny+1)){
      //The region is a rectangle, so there's nothing to walk around
      for(const auto &[ax,ay]: txy){
        for(int j=0;j<P;j++)
          row[j] = std::max(std::abs(ax-txy[j].first),std::abs(ay-txy[j].second));
        region.dist.push_row(row,prev);
        std::swap(row,prev);
      }
      ret.push_back(std::move(region));
      return;
    }

    //Build a planar graph in which all distances are doubled
    if(center.empty()){
      center.assign(vertex.size(),-1);
    }
    const auto full = [&](const int x, const int y){ //Is the 2x2 block with this top-left all inside?
      return ok(x,y) && ok(x+1,y) && ok(x,y+1) && ok(x+1,y+1);
    };

    std::vector<size_t> center_cells;
    int32_t vertices = cells.size();
    for(const auto &[x,y]: cells)
      if(full(x,y)){
        center[to_index(x,y)] = vertices++;
        center_cells.push_back(to_index(x,y));
      }

    //Each cell gives rise to about 16 half-edges, which are indexed by int32_t
    if(vertices>std::numeric_limits<int32_t>::max()/12){
      throw std::runtime_error("Flat is too large to process within one tile. Use smaller tiles.");
    }

    PlaneGraph g;
    g.start.reserve(vertices+1);
    g.source.reserve(vertices);
    g.adj.reserve(16*static_cast<size_t>(center_cells.size())+4*cells.size());
    const auto add_edge = [&](const int32_t to, const int32_t weight){
      g.adj.push_back({to,  weight, -1});
      g.adj.push_back({to, -weight, -1});
    };
    for(size_t c=0;c<cells.size();c++){
      const auto [x,y] = cells[c];
      //Blocks to the NE, SE, SW, NW
      int32_t block[4];
      for(int q=0;q<4;q++){
        const int bx = x-(q>=2);
        const int by = y-(q==0 || q==3);
        block[q] = (bx>=0 && by>=0) ? center[to_index(bx,by)] : -1;
      }
      for(int n=0;n<8;n++){
        if(marker_of[c]==n){
          g.adj.push_back({-1,0,-1});
        }
        const int nx = x+cwx[n];
        const int ny = y+cwy[n];
        if(n%2==1){
          if(block[n/2]!=-1){
            add_edge(block[n/2],1);
          } else if(ok(nx,ny)){
            add_edge(vertex[to_index(nx,ny)],2);
          }
        } else if(block[n/2]==-1 && block[(n/2+3)%4]==-1 && ok(nx,ny)){
          add_edge(vertex[to_index(nx,ny)],2);
        }
      }
      g.close_vertex(source_of[c]);
    }
    for(const auto i: center_cells){
      add_edge(vertex[i],        1);
      add_edge(vertex[i+1],      1);
      add_edge(vertex[i+width+1],1);
      add_edge(vertex[i+width],  1);
      g.close_vertex(-1);
    }
    for(const auto i: center_cells)
      center[i] = -1;

    //Pair up the half-edges. Two vertices are joined by at most one edge in each
    //direction at this point.
    for(int32_t v=0;v<g.size();v++)
    for(int32_t p=g.start[v];p<g.start[v+1];p++){
      auto &h = g.adj[p];
      if(h.weight<=0){
        continue;
      }
      for(int32_t o=g.start[h.other];o<g.start[h.other+1];o++)
        if(g.adj[o].other==v && g.adj[o].weight<0){
          h.twin        = o;
          g.adj[o].twin = p;
          break;
        }
    }

    std::vector<Target> targets(P);
    for(int j=0;j<P;j++)
      targets[j] = {vertex[to_index(txy[j].first,txy[j].second)],0};

    const auto emit = [&](const std::vector<Target> &tgts, const std::vector<int32_t> &dist){
      for(int j=0;j<P;j++)
        row[j] = (dist[tgts[j].vertex]+tgts[j].offset)/2;
      region.dist.push_row(row,prev);
      std::swap(row,prev);
    };

    std::vector<int32_t> da, db, order, order_b;
    shortest_paths(g, targets[P-1].vertex, db, order_b);
    if(P>1){
      shortest_paths(g, targets[0].vertex, da, order);
      auto prob = contract(g, targets, 0, P-1, da, db, order);
      g         = PlaneGraph();
      solve(std::move(prob), 0, P-1, emit);
    }
    emit(targets, db);

    ret.push_back(std::move(region));
  });

  return ret;
}

}
