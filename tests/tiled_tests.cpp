#include "doctest.h"

#include <richdem/common/Array2D.hpp>
#include <richdem/depressions/depressions.hpp>
#include <richdem/tiled/fill_depressions.hpp>

#include <cstdint>
#include <limits>
#include <random>
#include <type_traits>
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
  std::vector<tiled::TileSummary<T>> summaries(missing.size());

  for(size_t t=0;t<tiles.size();t++){
    if(missing[t])
      continue;
    const int x0 = xs[t%grid_width], x1 = xs[t%grid_width+1];
    const int y0 = ys[t/grid_width], y1 = ys[t/grid_width+1];
    //Tiles may be stored upside down or back to front
    const bool flip_x = gen()%2;
    const bool flip_y = gen()%2;
    tiles[t].resize(x1-x0, y1-y0);
    tiles[t].setNoData(dem.noData());
    for(int y=y0;y<y1;y++)
    for(int x=x0;x<x1;x++)
      tiles[t](flip_x ? x1-1-x : x-x0, flip_y ? y1-1-y : y-y0) = dem(x,y);

    summaries[t] = tiled::SummarizeTile<topo>(tiles[t], watersheds[t]);
    if(flip_x) summaries[t].flipHorizontal();
    if(flip_y) summaries[t].flipVertical();
    if(flip_x) tiles[t].flipHorz(), watersheds[t].flipHorz();
    if(flip_y) tiles[t].flipVert(), watersheds[t].flipVert();
  }

  const auto levels = tiled::SolveTiles<topo>(summaries, grid_width);

  auto ret = dem;
  for(size_t t=0;t<tiles.size();t++){
    if(missing[t])
      continue;
    tiled::FinishTile(tiles[t], watersheds[t], levels[t]);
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
    dem.setNoData(no_data);
    for(auto i=dem.i0();i<dem.size();i++)
      dem(i) = (hole_odds>0 && gen()%hole_odds==0) ? no_data : T(1+gen()%relief);

    const auto xs = random_cuts(width,  gen);
    const auto ys = random_cuts(height, gen);
    std::vector<bool> missing((xs.size()-1)*(ys.size()-1), false);
    if(gen()%2)
      for(size_t t=0;t<missing.size();t++)
        missing[t] = gen()%6==0;

    //Missing tiles are the same as tiles made of NoData
    for(size_t t=0;t<missing.size();t++)
      if(missing[t])
        for(int y=ys[t/(xs.size()-1)];y<ys[t/(xs.size()-1)+1];y++)
        for(int x=xs[t%(xs.size()-1)];x<xs[t%(xs.size()-1)+1];x++)
          dem(x,y) = no_data;

    const auto tiled = fill_tiles<topo>(dem, xs, ys, missing, gen);
    FillDepressions<topo>(dem);

    int differences = 0;
    for(auto i=dem.i0();i<dem.size();i++)
      differences += dem.isNoData(i) ? !tiled.isNoData(i) : dem(i)!=tiled(i);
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
    return tiled::SummarizeTile<Topology::D8>(dem, watersheds);
  };
  CHECK_NOTHROW(tiled::SolveTiles<Topology::D8>(std::vector{summary(3,2), summary(4,2)}, 2));
  CHECK_THROWS_AS(tiled::SolveTiles<Topology::D8>(std::vector{summary(3,2), summary(3,3)}, 2), std::invalid_argument);
  CHECK_THROWS_AS(tiled::SolveTiles<Topology::D8>(std::vector{summary(3,2), summary(4,2)}, 1), std::invalid_argument);
  CHECK_THROWS_AS(tiled::SolveTiles<Topology::D8>(std::vector{summary(3,2), summary(3,2)}, 3), std::invalid_argument);
}
