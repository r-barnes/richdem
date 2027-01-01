#include "doctest.h"

#include <richdem/common/array2d.hpp>
#include <richdem/common/grid_cell.hpp>
#include <richdem/flats/flats.hpp>
#include <richdem/tiled/boundary_distances.hpp>
#include <richdem/tiled/flat_resolution.hpp>
#include <richdem/tiled/layout.hpp>

#include <algorithm>
#include <cstdint>
#include <cstdlib>
#include <limits>
#include <random>
#include <stdexcept>
#include <type_traits>
#include <vector>

using namespace richdem;

namespace {

///Splits `length` into random pieces and returns where each begins, plus the end
std::vector<int> random_cuts(const int length, const int longest, std::mt19937 &gen){
  std::vector<int> cuts = {0};
  while(cuts.back()<length)
    cuts.push_back(std::min<int>(length, cuts.back()+1+gen()%longest));
  return cuts;
}

template<class T>
void set_block(Array2D<T> &grid, const int x0, const int y0, const int x1, const int y1, const T value){
  for(int y=y0;y<std::min<int64_t>(grid.height(),y1);y++)
  for(int x=x0;x<std::min<int64_t>(grid.width(), x1);x++)
    grid(x,y) = value;
}

///Finds flow directions tile by tile. Missing tiles are given NoData.
template<class T>
Array2D<uint8_t> flat_tiles(
  const Array2D<T> &dem, const std::vector<int> &xs, const std::vector<int> &ys, const std::vector<bool> &missing
){
  const int grid_width = xs.size()-1;
  std::vector<Array2D<T>> tiles(missing.size());
  std::vector<tiled::FlatSummary<T>> summaries(missing.size());
  for(size_t t=0;t<tiles.size();t++){
    if(missing[t]){
      continue;
    }
    const int x0 = xs[t%grid_width], x1 = xs[t%grid_width+1];
    const int y0 = ys[t/grid_width], y1 = ys[t/grid_width+1];
    tiles[t].resize(x1-x0, y1-y0);
    if(dem.has_no_data()){
      tiles[t].set_no_data(dem.no_data());
    }
    for(int y=y0;y<y1;y++)
    for(int x=x0;x<x1;x++)
      tiles[t](x-x0,y-y0) = dem(x,y);
    summaries[t] = tiled::summarize_flats(tiles[t]);
  }

  const auto solutions = tiled::solve_flats(summaries, grid_width);

  Array2D<uint8_t> ret(dem.width(), dem.height(), FLOWDIR_NO_DATA);
  for(size_t t=0;t<tiles.size();t++){
    if(missing[t]){
      continue;
    }
    Array2D<uint8_t> flowdirs;
    tiled::finish_flats(tiles[t], solutions[t], flowdirs);
    for(int y=0;y<flowdirs.height();y++)
    for(int x=0;x<flowdirs.width();x++)
      ret(xs[t%grid_width]+x, ys[t/grid_width]+y) = flowdirs(x,y);
  }
  return ret;
}

///Number of cells for which processing tiles gives a different result than processing
///the whole DEM
template<class T>
int differences(
  const Array2D<T> &dem, const std::vector<int> &xs, const std::vector<int> &ys, const std::vector<bool> &missing
){
  Array2D<uint8_t> whole;
  resolve_flats_flowdirs(dem, whole);
  const auto tiled = flat_tiles(dem, xs, ys, missing);
  int ret = 0;
  for(auto i=dem.i0();i<dem.size();i++)
    ret += whole(i)!=tiled(i);
  return ret;
}

///As above, but with equally-sized tiles
template<class T>
int differences(const Array2D<T> &dem, const int tile_width, const int tile_height){
  std::vector<int> xs = {0}, ys = {0};
  while(xs.back()<dem.width())
    xs.push_back(std::min<int64_t>(dem.width(), xs.back()+tile_width));
  while(ys.back()<dem.height())
    ys.push_back(std::min<int64_t>(dem.height(), ys.back()+tile_height));
  return differences(dem, xs, ys, std::vector<bool>((xs.size()-1)*(ys.size()-1), false));
}

}



TEST_CASE("Perimeter coordinates are the inverse of perimeter indices"){
  for(int width=1;width<6;width++)
  for(int height=1;height<6;height++){
    const tiled::TileSize size{width, height};
    size.for_perimeter([&](const int x, const int y){
      CHECK(size.coordinates(size.index(x,y))==std::pair<int32_t,int32_t>(x,y));
    });

    //Going clockwise visits the same cells. Each is next to the last.
    std::vector<int> visits(size.perimeter(), 0);
    int last_x = 0;
    int last_y = 0;
    tiled::for_perimeter_clockwise(size, [&](const int x, const int y, int){
      visits.at(size.index(x,y))++;
      CHECK(std::max(std::abs(x-last_x),std::abs(y-last_y))<=1);
      last_x = x;
      last_y = y;
    });
    CHECK(visits==std::vector<int>(size.perimeter(), 1));
  }
}



TEST_CASE("Boundary distances match breadth-first search"){
  std::mt19937 gen(12345);
  for(int rep=0;rep<1000;rep++){
    const int width   = 1+gen()%22;
    const int height  = 1+gen()%22;
    const int percent = 30+gen()%71;
    Array2D<uint8_t> inside(width, height, 0);
    for(auto i=inside.i0();i<inside.size();i++)
      inside(i) = static_cast<int>(gen()%100)<percent;

    const tiled::TileSize size{width, height};
    const uint32_t P = size.perimeter();
    std::vector<int32_t> found(P*P, -1);
    std::vector<int32_t> row;
    for(const auto &region: tiled::boundary_distances(size, [&](const int x, const int y){ return inside(x,y)!=0; }))
    for(size_t i=0;i<region.terminals.size();i++){
      region.dist.get_row(i, row);
      for(size_t j=0;j<row.size();j++)
        found[region.terminals[i]*P+region.terminals[j]] = row[j];
    }

    int wrong = 0;
    size.for_perimeter([&](const int x0, const int y0){
      Array2D<int32_t> dist(width, height, -1);
      std::vector<GridCell> queue;
      if(inside(x0,y0)){
        dist(x0,y0) = 0;
        queue.emplace_back(x0,y0);
      }
      for(size_t i=0;i<queue.size();i++){
        const auto c = queue[i];
        for(int n=1;n<=8;n++){
          const int nx = c.x+d8x[n];
          const int ny = c.y+d8y[n];
          if(dist.in_grid(nx,ny) && inside(nx,ny) && dist(nx,ny)==-1){
            dist(nx,ny) = dist(c.x,c.y)+1;
            queue.emplace_back(nx,ny);
          }
        }
      }
      size.for_perimeter([&](const int x, const int y){
        wrong += dist(x,y)!=found[size.index(x0,y0)*P+size.index(x,y)];
      });
    });
    CHECK(wrong==0);
  }
}



TEST_CASE("Blocks which are too large for 32-bit indices are rejected"){
  //Only the first few cells are looked at, and nothing is allocated
  const tiled::TileSize size{16385, 16385};
  CHECK_THROWS_AS(tiled::boundary_distances(size, [](const int x, const int){ return x==0; }), std::runtime_error);
  CHECK(tiled::boundary_distances(size, [](int, int){ return false; }).empty());
}



TEST_CASE("Regions can't be given numbers which are too large"){
  using tiled::flat_resolution_detail::checked_add;
  constexpr uint32_t MAX = std::numeric_limits<uint32_t>::max();
  CHECK(checked_add(0, 0)==0);
  CHECK(checked_add(MAX-5, 5)==MAX);
  CHECK(checked_add(MAX, 0)==MAX);
  CHECK_THROWS_AS(checked_add(MAX-5, 6), std::overflow_error);
  CHECK_THROWS_AS(checked_add(MAX, 1), std::overflow_error);
  CHECK_THROWS_AS(checked_add(1, uint64_t(MAX)+1), std::overflow_error);
}



TEST_CASE("The size of boundary distances is proportional to the perimeter"){
  //A flat which is full of holes, except at its perimeter
  const int width = 150;
  std::mt19937 gen(1);
  Array2D<uint8_t> inside(width, width, 1);
  for(int i=0;i<1000;i++)
    inside(1+gen()%(width-2), 1+gen()%(width-2)) = 0;
  const tiled::TileSize size{width, width};
  const auto regions = tiled::boundary_distances(size, [&](const int x, const int y){ return inside(x,y)!=0; });
  REQUIRE(regions.size()==1);
  CHECK(regions[0].terminals.size()==size.perimeter());
  CHECK(regions[0].dist.entries.size()<=6*size.perimeter());
}



TEST_CASE_TEMPLATE("Resolving flats in tiles is the same as in the whole DEM", T, uint8_t, int16_t, float, double){
  std::mt19937 gen(42);
  const std::vector<T> no_datas = {
    std::numeric_limits<T>::lowest(),
    std::numeric_limits<T>::max(),
    std::is_floating_point_v<T> ? std::numeric_limits<T>::quiet_NaN() : T(100)
  };

  int wrong = 0;
  for(int rep=0;rep<1000;rep++){
    const int width  = 1+gen()%45;
    const int height = 1+gen()%45;
    Array2D<T> dem(width, height, 5);
    const bool has_no_data = gen()%4!=0;
    const T no_data        = no_datas[gen()%3];
    if(has_no_data){
      dem.set_no_data(no_data);
    }

    //Speckles, some of which are outlets. Depressions aren't filled, so some flats can't
    //be drained.
    const int speckles = gen()%30;
    const int outlets  = 1+gen()%20;
    for(auto i=dem.i0();i<dem.size();i++)
      if(static_cast<int>(gen()%100)<speckles){
        dem(i) = gen()%outlets==0 ? 4 : 5+gen()%3;
      }

    //Plateaus and lakes
    for(int k=gen()%5;k>0;k--){
      const int x = gen()%width;
      const int y = gen()%height;
      set_block<T>(dem, x, y, x+1+gen()%15, y+1+gen()%15, 3+gen()%5);
    }

    if(has_no_data){
      for(int k=gen()%4;k>0;k--)
        dem(gen()%width, gen()%height) = no_data;
    }

    //NaN can be present without being NoData. It isn't part of any flat.
    if constexpr(std::is_floating_point_v<T>){
      if(gen()%4==0){
        for(int k=gen()%10;k>0;k--)
          dem(gen()%width, gen()%height) = std::numeric_limits<T>::quiet_NaN();
      }
    }

    const int longest = 1+gen()%16;
    const auto xs = random_cuts(width,  longest, gen);
    const auto ys = random_cuts(height, longest, gen);
    std::vector<bool> missing((xs.size()-1)*(ys.size()-1), false);
    if(has_no_data && gen()%2){
      for(size_t t=0;t<missing.size();t++)
        if(gen()%6==0){
          missing[t] = true;
          const auto tx = t%(xs.size()-1);
          const auto ty = t/(xs.size()-1);
          set_block(dem, xs[tx], ys[ty], xs[tx+1], ys[ty+1], no_data);
        }
    }

    wrong += differences(dem, xs, ys, missing);
  }
  CHECK(wrong==0);
}



TEST_CASE("Large flats with holes are resolved in tiles with long perimeters"){
  std::mt19937 gen(99);
  for(int rep=0;rep<24;rep++){
    const int width  = 150+gen()%150;
    const int height = 150+gen()%150;
    Array2D<float> dem(width, height, 5);
    const int holes = rep%4==0 ? 5 : 1+gen()%(width*height/3);
    for(int i=0;i<holes;i++)
      dem(gen()%width, gen()%height) = 6;
    //Otherwise, flats would drain from all sides
    dem.set_edges(6);
    for(int i=gen()%3;i>=0;i--)
      dem(1+gen()%(width-2), 0) = 5;

    CAPTURE(rep);
    const int longest = 40+gen()%150;
    const auto xs = random_cuts(width,  longest, gen);
    const auto ys = random_cuts(height, longest, gen);
    CHECK(differences(dem, xs, ys, std::vector<bool>((xs.size()-1)*(ys.size()-1), false))==0);
  }
}



TEST_CASE("Flats can wind back and forth between tiles"){
  //A channel which passes through most tiles many times and drains from only one end
  Array2D<int> dem(41, 41, 9);
  for(int y=1;y<40;y+=2)
    set_block(dem, 1, y, 40, y+1, 5);
  for(int y=2;y<39;y+=2)
    dem(y%4==0 ? 1 : 39, y) = 5;
  dem(39,40) = 1;
  for(const int size: {1,2,3,4,5,7,10,13,40,41}){
    CAPTURE(size);
    CHECK(differences(dem, size, size)==0);
  }

  Array2D<uint8_t> flowdirs;
  resolve_flats_flowdirs(dem, flowdirs);
  int undrained = 0;
  for(auto i=dem.i0();i<dem.size();i++)
    undrained += flowdirs(i)==NO_FLOW;
  CHECK(undrained==0);
}



TEST_CASE("Flats in tiles which don't fit together are rejected"){
  const auto summary = [](const int width, const int height){ return tiled::summarize_flats(Array2D<int>(width, height, 1)); };
  CHECK_NOTHROW(tiled::solve_flats(std::vector{summary(3,2), summary(4,2)}, 2));
  CHECK_THROWS_AS(tiled::solve_flats(std::vector{summary(3,2), summary(3,3)}, 2), std::invalid_argument);
  CHECK_THROWS_AS(summary(0,0), std::invalid_argument);

  const auto solutions = tiled::solve_flats(std::vector{summary(3,2)}, 1);
  Array2D<uint8_t> flowdirs;
  CHECK_THROWS_AS(tiled::finish_flats(Array2D<int>(4,4,1), solutions[0], flowdirs), std::invalid_argument);
  CHECK_THROWS_AS(tiled::finish_flats(Array2D<int>(2,3,1), solutions[0], flowdirs), std::invalid_argument); //Same perimeter
}



TEST_CASE("NaN which isn't NoData separates flats"){
  Array2D<float> dem(7, 7, 9);
  dem.set_no_data(-9999);
  set_block<float>(dem, 0, 3, 6, 4, 5);
  dem(3,3) = std::numeric_limits<float>::quiet_NaN();
  for(int size=1;size<=7;size++){
    CAPTURE(size);
    CHECK(differences(dem, size, size)==0);
  }
}



TEST_CASE("Distances across many tiles can be larger than those within a tile"){
  //A corridor through a row of tiles which drains from its left end. To simulate one which
  //winds around huge tiles, multiply the distances across each tile.
  constexpr int     TILES = 5;
  constexpr int     WIDTH = 10;
  constexpr int32_t SCALE = 1<<27;
  std::vector<tiled::FlatSummary<int>> summaries;
  for(int t=0;t<TILES;t++){
    Array2D<int> dem(WIDTH, 5, 9);
    set_block(dem, 0, 2, t==TILES-1 ? WIDTH-1 : WIDTH, 3, 5);
    summaries.push_back(tiled::summarize_flats(dem));
    REQUIRE(summaries.back().region_start.size()==2); //One region
    if(t>0){ //The first tile's distances were already used to find `towards`
      for(auto &e: summaries.back().entries)
        e.val *= SCALE;
    }
  }
  const auto solutions = tiled::solve_flats(summaries, TILES);

  //In each tile, there are WIDTH-3 steps between the ends of ring 1 and one more to each
  //end of ring 0. The next tile is another step away. The low edge's value is 1. Solutions
  //only have values for the perimeter's flat cells, which are the left and then right ends.
  int64_t expected = 1;
  for(int t=0;t<TILES;t++){
    CAPTURE(t);
    std::vector<int64_t> ends;
    if(t>0){ //Otherwise, this is the low edge
      ends.push_back(expected);
    }
    if(t<TILES-1){ //Otherwise, this is a wall
      expected += 2+static_cast<int64_t>(WIDTH-3)*(t>0 ? SCALE : 1);
      ends.push_back(expected);
      expected += 1;
    }
    CHECK(solutions[t].towards==ends);
  }
  CHECK(expected>std::numeric_limits<int32_t>::max());
}
