#include "doctest.h"

#include <richdem/common/array2d.hpp>
#include <richdem/depressions/depressions.hpp>
#include <richdem/interface.hpp>
#include <cereal/archives/binary.hpp>
#include <richdem/tiled/fill_depressions.hpp>
#include <richdem/tiled/flow_accumulation.hpp>
#include <richdem/tiled/layout.hpp>

#include <cmath>
#include <cstdint>
#include <limits>
#include <random>
#include <stdexcept>
#include <sstream>
#include <type_traits>
#include <set>
#include <vector>

using namespace richdem;

namespace {

///Splits `length` into random pieces and returns where each begins, plus the end
std::vector<int> random_cuts(const int length, std::mt19937 &gen){
  std::vector<int> cuts = {0};
  while(cuts.back()<length)
    cuts.push_back(std::min<int>(length, cuts.back()+1+gen()%8));
  return cuts;
}

///Fills `dem` tile by tile. The cells of tiles marked in `missing` are left as is.
template<Topology topo, class T>
Array2D<T> fill_tiles(
  const Array2D<T> &dem, const std::vector<int> &xs, const std::vector<int> &ys, const std::vector<bool> &missing, std::mt19937 &gen
){
  const int grid_width = xs.size()-1;
  std::vector<Array2D<T>> tiles(missing.size());
  std::vector<Array2D<tiled::watershed_t>> watersheds(missing.size());
  std::vector<tiled::FillSummary<T>> summaries(missing.size());

  for(size_t t=0;t<tiles.size();t++){
    if(missing[t]){
      continue;
    }
    const int x0 = xs[t%grid_width], x1 = xs[t%grid_width+1];
    const int y0 = ys[t/grid_width], y1 = ys[t/grid_width+1];
    //Tiles may be stored upside down or back to front
    const bool flip_x = gen()%2;
    const bool flip_y = gen()%2;
    tiles[t].resize(x1-x0, y1-y0);
    tiles[t].set_no_data(dem.no_data());
    for(int y=y0;y<y1;y++)
    for(int x=x0;x<x1;x++)
      tiles[t](flip_x ? x1-1-x : x-x0, flip_y ? y1-1-y : y-y0) = dem(x,y);

    summaries[t] = tiled::summarize_fill<topo>(tiles[t], watersheds[t]);
    summaries[t].flip(flip_x, flip_y);
    if(flip_x){
      tiles[t].flip_horz(), watersheds[t].flip_horz();
    }
    if(flip_y){
      tiles[t].flip_vert(), watersheds[t].flip_vert();
    }
  }

  const auto levels = tiled::solve_fill<topo>(summaries, grid_width);

  auto ret = dem;
  for(size_t t=0;t<tiles.size();t++){
    if(missing[t]){
      continue;
    }
    tiled::finish_fill(tiles[t], watersheds[t], levels[t]);
    for(int y=0;y<tiles[t].height();y++)
    for(int x=0;x<tiles[t].width();x++)
      ret(xs[t%grid_width]+x, ys[t/grid_width]+y) = tiles[t](x,y);
  }
  return ret;
}

template<Topology topo, class T>
void check_tiled_fill(){
  std::mt19937 gen(42);
  const std::vector<T> no_datas = {
    std::numeric_limits<T>::lowest(),
    std::numeric_limits<T>::max(),
    std::is_floating_point_v<T> ? std::numeric_limits<T>::quiet_NaN() : T(100)
  };

  for(int rep=0;rep<600;rep++){
    const int width     = 1+gen()%30;
    const int height    = 1+gen()%30;
    const int relief    = 2+gen()%40;
    const T no_data     = no_datas[gen()%3];
    const int hole_odds = std::vector<int>{0, 4, 30}[gen()%3];

    Array2D<T> dem(width, height, 0);
    dem.set_no_data(no_data);
    for(auto i=dem.i0();i<dem.size();i++)
      dem(i) = (hole_odds>0 && gen()%hole_odds==0) ? no_data : T(1+gen()%relief);

    const auto xs = random_cuts(width,  gen);
    const auto ys = random_cuts(height, gen);
    std::vector<bool> missing((xs.size()-1)*(ys.size()-1), false);
    if(gen()%2){
      for(size_t t=0;t<missing.size();t++)
        missing[t] = gen()%6==0;
    }

    //Missing tiles are the same as tiles made of NoData
    for(size_t t=0;t<missing.size();t++)
      if(missing[t]){
        for(int y=ys[t/(xs.size()-1)];y<ys[t/(xs.size()-1)+1];y++)
        for(int x=xs[t%(xs.size()-1)];x<xs[t%(xs.size()-1)+1];x++)
          dem(x,y) = no_data;
      }

    const auto tiled = fill_tiles<topo>(dem, xs, ys, missing, gen);
    fill_depressions_in_place<topo>(dem);

    int differences = 0;
    for(auto i=dem.i0();i<dem.size();i++)
      differences += dem.is_no_data(i) ? !tiled.is_no_data(i) : dem(i)!=tiled(i);
    CHECK(differences==0);
  }
}

}



TEST_CASE_TEMPLATE("Filling tiles is the same as filling the whole DEM", T, uint8_t, int16_t, float, double){
  SUBCASE("D8"){ check_tiled_fill<Topology::D8, T>(); }
  SUBCASE("D4"){ check_tiled_fill<Topology::D4, T>(); }
}



TEST_CASE("Tiles which don't fit together are rejected"){
  const auto summary = [](const int width, const int height){
    Array2D<int> dem(width, height, 1);
    Array2D<tiled::watershed_t> watersheds;
    return tiled::summarize_fill<Topology::D8>(dem, watersheds);
  };
  CHECK_NOTHROW(tiled::solve_fill<Topology::D8>(std::vector{summary(3,2), summary(4,2)}, 2));
  CHECK_THROWS_AS(tiled::solve_fill<Topology::D8>(std::vector{summary(3,2), summary(3,3)}, 2), std::invalid_argument);
  CHECK_THROWS_AS(tiled::solve_fill<Topology::D8>(std::vector{summary(3,2), summary(4,2)}, 1), std::invalid_argument);
  CHECK_THROWS_AS(tiled::solve_fill<Topology::D8>(std::vector{summary(3,2), summary(3,2)}, 3), std::invalid_argument);
}



TEST_CASE("Tiles which are too large are rejected"){
  constexpr int64_t max = std::numeric_limits<int32_t>::max();
  //Would be 1 if truncated to 32 bits
  CHECK_THROWS_AS(tiled::TileSize(4294967297, 1), std::invalid_argument);
  CHECK_THROWS_AS(tiled::TileSize(1, 4294967297), std::invalid_argument);
  CHECK_THROWS_AS(tiled::TileSize(max+1, 1),      std::invalid_argument);
  CHECK_THROWS_AS(tiled::TileSize(-1, 1),         std::invalid_argument);
  CHECK_THROWS_AS(tiled::TileSize(1, -1),         std::invalid_argument);
  CHECK_THROWS_AS(tiled::TileSize(1, 0),          std::invalid_argument);
  //The dimensions are fine, but the perimeter is too long
  CHECK_THROWS_AS(tiled::TileSize(max, max),      std::invalid_argument);

  CHECK(tiled::TileSize(max, 1).perimeter()==max);
  CHECK(tiled::TileSize(max, 2).perimeter()==2*max);
  CHECK(tiled::TileSize(0, 0).empty());
  CHECK(tiled::TileSize().empty());

  //Sizes are also checked when they're received from another process
  std::stringstream ss;
  {
    cereal::BinaryOutputArchive out(ss);
    out(int64_t{4294967297}, int64_t{1});
  }
  cereal::BinaryInputArchive in(ss);
  tiled::TileSize size;
  CHECK_THROWS_AS(in(size), std::invalid_argument);
}

TEST_CASE("Perimeters are numbered consistently"){
  for(int width=1;width<6;width++)
  for(int height=1;height<6;height++){
    const tiled::TileSize size{width, height};
    std::set<std::pair<int,int>> seen;
    std::vector<int> values;
    uint32_t next = 0;
    size.for_perimeter([&](const int x, const int y){
      CHECK(size.on_perimeter(x,y));
      CHECK(size.index(x,y)==next++);
      seen.emplace(x,y);
      values.push_back(10*x+y);
    });
    CHECK(next==size.perimeter());
    CHECK(seen.size()==next);

    int expected = 0;
    for(int y=0;y<height;y++)
    for(int x=0;x<width;x++)
      expected += size.on_perimeter(x,y);
    CHECK(static_cast<int>(next)==expected);

    const auto flipped = size.flip(values, true, false);
    size.for_perimeter([&](const int x, const int y){
      CHECK(flipped[size.index(x,y)]==10*(width-1-x)+y);
    });
  }
}



namespace {

///Accumulates flow tile by tile
Array2D<double> accumulate_tiles(
  const Array2D<uint8_t> &flowdirs, const Array2D<double> &weights, const std::vector<int> &xs, const std::vector<int> &ys, const std::vector<bool> &missing
){
  const int grid_width = xs.size()-1;
  std::vector<Array2D<uint8_t>> tiles(missing.size());
  std::vector<Array2D<double>>  accums(missing.size());
  std::vector<tiled::AccumulationSummary> summaries(missing.size());

  for(size_t t=0;t<tiles.size();t++){
    if(missing[t]){
      continue;
    }
    const int x0 = xs[t%grid_width], x1 = xs[t%grid_width+1];
    const int y0 = ys[t/grid_width], y1 = ys[t/grid_width+1];
    tiles[t].resize(x1-x0, y1-y0);
    tiles[t].set_no_data(flowdirs.no_data());
    Array2D<double> tile_weights(x1-x0, y1-y0);
    for(int y=y0;y<y1;y++)
    for(int x=x0;x<x1;x++){
      tiles[t](x-x0,y-y0)     = flowdirs(x,y);
      tile_weights(x-x0,y-y0) = weights(x,y);
    }
    summaries[t] = tiled::summarize_accumulation(tiles[t], accums[t], {tile_weights.data(), x1-x0, y1-y0});
  }

  const auto entering = tiled::solve_accumulation(summaries, grid_width);

  Array2D<double> ret(flowdirs.width(), flowdirs.height(), ACCUM_NO_DATA);
  for(size_t t=0;t<tiles.size();t++){
    if(missing[t]){
      continue;
    }
    tiled::finish_accumulation(tiles[t], accums[t], entering[t]);
    for(int y=0;y<tiles[t].height();y++)
    for(int x=0;x<tiles[t].width();x++)
      ret(xs[t%grid_width]+x, ys[t/grid_width]+y) = accums[t](x,y);
  }
  return ret;
}

}



TEST_CASE("Accumulating flow in tiles is the same as in the whole grid"){
  std::mt19937 gen(43);
  for(int rep=0;rep<3000;rep++){
    const int width     = 1+gen()%30;
    const int height    = 1+gen()%30;
    const int hole_odds = std::vector<int>{0, 5, 50}[gen()%3];
    const uint8_t no_data = 255;

    //Give each cell a random priority and make it flow towards a random neighbour with
    //a lower one. There can't be loops, but paths wind between tiles far more than they
    //do in terrain. Low cells flow anywhere, including off of the grid.
    std::vector<int> priority(width*height);
    const int winding = 1+gen()%3;
    for(int y=0;y<height;y++)
    for(int x=0;x<width;x++)
      priority[y*width+x] = winding==1 ? gen()%1000 : ((y%4<2) ? x : width-x)*(winding-1)*5+y*7+gen()%8;

    Array2D<uint8_t> flowdirs(width, height, NO_FLOW);
    flowdirs.set_no_data(no_data);
    Array2D<double> weights(width, height, 0);
    for(int y=0;y<height;y++)
    for(int x=0;x<width;x++){
      weights(x,y) = gen()%10; //Integers, so that sums are exact
      if(hole_odds>0 && gen()%hole_odds==0){
        flowdirs(x,y) = no_data;
        continue;
      }
      std::vector<int> choices;
      for(int n=1;n<=8;n++){
        const int nx = x+d8x[n];
        const int ny = y+d8y[n];
        if(!flowdirs.in_grid(nx,ny) ? gen()%4==0 : priority[ny*width+nx]<priority[y*width+x]){
          choices.push_back(n);
        }
      }
      if(!choices.empty()){
        flowdirs(x,y) = choices[gen()%choices.size()];
      }
    }

    const auto xs = random_cuts(width,  gen);
    const auto ys = random_cuts(height, gen);
    std::vector<bool> missing((xs.size()-1)*(ys.size()-1), false);
    if(gen()%2){
      for(size_t t=0;t<missing.size();t++)
        missing[t] = gen()%6==0;
    }
    for(size_t t=0;t<missing.size();t++)
      if(missing[t]){
        for(int y=ys[t/(xs.size()-1)];y<ys[t/(xs.size()-1)+1];y++)
        for(int x=xs[t%(xs.size()-1)];x<xs[t%(xs.size()-1)+1];x++)
          flowdirs(x,y) = no_data;
      }

    const auto tiled = accumulate_tiles(flowdirs, weights, xs, ys, missing);
    Array2D<double> whole(width, height);
    flow_accumulation_from_d8<uint8_t>(
      {flowdirs.data(), width, height}, {whole.data(), width, height}, no_data, {weights.data(), width, height}
    );

    int differences = 0;
    for(int i=0;i<width*height;i++)
      differences += whole(i)!=tiled(i);
    CHECK(differences==0);
  }
}



TEST_CASE("Finishing a tile handles paths which join, few paths, and fractions of flow"){
  constexpr int N = 64;
  //Every row flows right into the last column, which flows down
  Array2D<uint8_t> comb(N, N, 5);
  comb.set_no_data(255);
  for(int y=0;y<N;y++)
    comb(N-1,y) = y<N-1 ? 7 : NO_FLOW;
  //All rows join a channel which winds back and forth over the rest of the tile
  Array2D<uint8_t> channel(N, N, NO_FLOW);
  channel.set_no_data(255);
  for(int y=0;y<N;y++){
    channel(0,y) = 5;
    channel(1,y) = y<N-1 ? 7 : 5;
  }
  for(int x=2;x<N;x++)
  for(int y=0;y<N;y++){
    const bool up = x%2==0;
    channel(x,y)  = up ? (y>0 ? 3 : 5) : (y<N-1 ? 7 : 5);
  }

  //Nearly every cell is on the perimeter, and flow joins at each of them
  Array2D<uint8_t> narrow(N, 1, 5);
  narrow.set_no_data(255);
  {
    Array2D<double> accum;
    const auto summary = tiled::summarize_accumulation(narrow, accum);
    tiled::finish_accumulation(narrow, accum, std::vector<double>(summary.size.perimeter(), 1));
    bool right = true;
    for(int x=0;x<N;x++)
      right = right && accum(x,0)==2*(x+1); //Half is generated here and half enters
    CHECK(right);
  }

  for(auto *const flowdirs: {&comb, &channel})
  for(const int every: {1, 7, 64}){
    //No other cells generate flow, so the results are due to finish_accumulation()
    Array2D<double> weights(N, N, 0), accum;
    const auto summary = tiled::summarize_accumulation(*flowdirs, accum, {weights.data(), N, N});
    std::vector<double> entering(summary.size.perimeter(), 0);
    for(int y=0;y<N;y+=every){
      entering[summary.size.index(0,y)] = 0.1+y/3.;
      weights(0,y)                      = 0.1+y/3.;
    }
    tiled::finish_accumulation(*flowdirs, accum, entering);

    //The same flow, but generated within the tile
    Array2D<double> expected(N, N);
    flow_accumulation_from_d8<uint8_t>(
      {flowdirs->data(), N, N}, {expected.data(), N, N}, uint8_t(255), {weights.data(), N, N}
    );
    double worst = 0;
    for(auto i=accum.i0();i<accum.size();i++)
      worst = std::max(worst, std::abs(accum(i)-expected(i)));
    CHECK(worst<1e-9);
    CHECK(expected.max()>0);
  }
}



TEST_CASE("Loops between tiles are detected"){
  //1 flows left and 5 flows right
  Array2D<uint8_t> left(1, 1, 5), right(1, 1, 1);
  Array2D<double> accum;
  const std::vector<tiled::AccumulationSummary> tiles = {
    tiled::summarize_accumulation(left,  accum),
    tiled::summarize_accumulation(right, accum)
  };
  CHECK_THROWS_AS(tiled::solve_accumulation(tiles, 2), std::invalid_argument);
  CHECK_NOTHROW(tiled::solve_accumulation(tiles, 1));
}
