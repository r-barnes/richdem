//The algorithms are verified against independent references by the Python tests
//(wrappers/pyrichdem/tests), which use this same interface. The tests here cover
//using it from C++ and algorithms which it doesn't expose.
#include "doctest.h"

#include <richdem/depressions/Barnes2014.hpp>
#include <richdem/depressions/depressions.hpp>
#include <richdem/depressions/Lindsay2016.hpp>
#include <richdem/depressions/Wei2018.hpp>
#include <richdem/depressions/Zhou2016.hpp>
#include <richdem/flats/flats.hpp>
#include <richdem/flowmet/d8_flowdirs.hpp>
#include <richdem/interface.hpp>

#include <cmath>
#include <limits>
#include <random>
#include <stdexcept>
#include <vector>

using namespace richdem;

template<class T>
GridView<const T> cview(const std::vector<T> &vec, const int64_t width){
  return {vec.data(), width, static_cast<int64_t>(vec.size())/width};
}

template<class T>
GridView<T> view(std::vector<T> &vec, const int64_t width){
  return {vec.data(), width, static_cast<int64_t>(vec.size())/width};
}



TEST_CASE("Interface: Filling depressions"){
  //Contains a depression and a NoData cell into which its neighbours drain
  const std::vector<int> dem = {
    9, 9, 9,  9,  9, 9,
    9, 1, 9,  5,  6, 9,
    9, 9, 9, -1,  7, 9,
    9, 9, 9,  9,  9, 7
  };
  const std::vector<int> expected = {
    9, 9, 9,  9,  9, 9,
    9, 9, 9,  5,  6, 9,
    9, 9, 9, -1,  7, 9,
    9, 9, 9,  9,  9, 7
  };
  std::vector<int> out(dem.size());

  CHECK(has_depressions(cview(dem, 6), -1));
  fill_depressions(cview(dem, 6), view(out, 6), -1);
  CHECK(out==expected);
  CHECK(!has_depressions(cview(out, 6), -1));

  //In-place
  out = dem;
  fill_depressions(cview(out, 6), view(out, 6), -1);
  CHECK(out==expected);
}



TEST_CASE("Interface: D4 flow accumulation"){
  //Each cell drains to its lowest neighbour, but not to the diagonal 3
  const std::vector<double> dem = {
    99, 99, 99, 99, 99,
    99,  9,  8,  7, 99,
    99,  4,  5,  6, 99,
     3, 99, 99, 99, 99
  };
  const std::vector<double> expected = {
    1, 1, 1, 1, 1,
    1, 1, 1, 1, 1,
    1, 6, 4, 2, 1,
    1, 1, 1, 1, 1
  };
  std::vector<float>  props(9*dem.size());
  std::vector<double> accum(dem.size());
  flow_proportions_d4(cview(dem, 5), props.data());
  flow_accumulation(props.data(), view(accum, 5));
  CHECK(accum==expected);
}



TEST_CASE("D8 flow directions follow the steepest slope"){
  //The southeast neighbour is the lowest, but it's farther away
  Array2D<float> dem(3, 3, 120);
  dem(1,1) = 100;
  dem(2,1) = 90;
  dem(2,2) = 88;
  Array2D<d8_flowdir_t> flowdirs;
  d8_flow_directions(dem, flowdirs);
  CHECK(int(flowdirs(1,1))==5);

  dem(2,2) = 80;
  d8_flow_directions(dem, flowdirs);
  CHECK(int(flowdirs(1,1))==6);
}



TEST_CASE_TEMPLATE("Breaching", T, double, int16_t, uint8_t){
  std::mt19937 gen(7);
  const T no_data = std::is_floating_point_v<T> ? std::numeric_limits<T>::quiet_NaN() : T(99);
  for(int rep=0;rep<200;rep++){
    const int width  = 3+gen()%20;
    const int height = 3+gen()%20;
    Array2D<T> dem(width, height, 0);
    dem.setNoData(no_data);
    for(int i=0;i<width*height;i++)
      dem(i) = gen()%10==0 ? no_data : T(gen()%20);

    //Breaching everything leaves nothing to fill
    auto complete = dem;
    CompleteBreaching_Lindsay2016<Topology::D8>(complete);
    CHECK(!HasDepressions<Topology::D8>(complete));

    //A limit which is never exceeded has no effect
    auto selective = dem;
    SelectiveBreaching_Lindsay2016<Topology::D8>(selective, width*height, 20);
    CHECK(selective==complete);

    //No cell is lowered by more than the limit
    selective = dem;
    SelectiveBreaching_Lindsay2016<Topology::D8>(selective, width*height, 3);
    for(int i=0;i<width*height;i++)
      if(!dem.isNoData(i))
        CHECK(dem(i)-selective(i)<=3);

    //The same goes for constrained breaching
    auto constrained = dem;
    ConstrainedBreaching_Lindsay2016<Topology::D8>(constrained, width*height, 20);
    CHECK(constrained==complete);
    constrained = dem;
    ConstrainedBreaching_Lindsay2016<Topology::D8>(constrained, 1+gen()%5, 3);
    for(int i=0;i<width*height;i++)
      if(!dem.isNoData(i))
        CHECK(dem(i)-constrained(i)<=3);

    //Filling what remains never raises cells above where filling alone would
    auto filled = dem;
    FillDepressions<Topology::D8>(filled);
    FillDepressions<Topology::D8>(constrained);
    for(int i=0;i<width*height;i++)
      if(!dem.isNoData(i))
        CHECK(constrained(i)<=filled(i));
  }
}



TEST_CASE("Flow directions drain flats regardless of the value of NoData"){
  std::mt19937 gen(8);
  for(int rep=0;rep<200;rep++){
    const int width  = 3+gen()%20;
    const int height = 3+gen()%20;
    Array2D<double> dem(width, height, 0);
    dem.setNoData(NAN);
    for(int i=0;i<width*height;i++)
      dem(i) = gen()%10==0 ? NAN : gen()%5;
    FillDepressions<Topology::D8>(dem);

    Array2D<d8_flowdir_t> expected;
    for(const double no_data: {-9999., 9999., static_cast<double>(NAN)}){
      auto filled = dem;
      filled.setNoData(no_data);
      for(int i=0;i<width*height;i++)
        if(dem.isNoData(i))
          filled(i) = no_data;
      Array2D<d8_flowdir_t> flowdirs;
      ResolveFlatsFlowdirs(filled, flowdirs);
      if(no_data==-9999)
        expected = flowdirs;
      CHECK(flowdirs==expected);
      for(int y=0;y<height;y++)
      for(int x=0;x<width;x++){
        //Follow the flow until it leaves the DEM
        int cx=x, cy=y, steps=0;
        while(filled.inGrid(cx,cy) && !filled.isNoData(cx,cy) && flowdirs(cx,cy)!=NO_FLOW && steps<=width*height){
          const int n = flowdirs(cx,cy);
          cx += d8x[n];
          cy += d8y[n];
          steps++;
        }
        CHECK((!filled.inGrid(cx,cy) || filled.isNoData(cx,cy)));
      }
    }
  }
}



TEST_CASE("Interface: Flow accumulation from D8"){
  SUBCASE("All left"){
    const std::vector<int> flowdirs(7*5, 1);
    std::vector<double> accum(flowdirs.size());
    flow_accumulation_from_d8(cview(flowdirs, 7), view(accum, 7));
    for(size_t i=0;i<accum.size();i++)
      CHECK(accum[i]==7-i%7);
  }

  SUBCASE("Snake"){
    const std::vector<int> flowdirs = {
      0, 0, 0, 0, 0, 0, 0,
      0, 7, 1, 7, 1, 7, 0,
      0, 7, 3, 7, 3, 7, 0,
      0, 1, 3, 1, 3, 1, 0,
      0, 0, 0, 0, 0, 0, 0
    };
    const std::vector<double> expected = {
       1,  1,  1, 1, 1, 1, 1,
       1, 13, 12, 7, 6, 1, 1,
       1, 14, 11, 8, 5, 2, 1,
      16, 15, 10, 9, 4, 3, 1,
       1,  1,  1, 1, 1, 1, 1
    };
    std::vector<double> accum(flowdirs.size());
    flow_accumulation_from_d8(cview(flowdirs, 7), view(accum, 7));
    CHECK(accum==expected);
  }
}



TEST_CASE("Interface: Fill-Spill-Merge"){
  std::vector<double> dem = {
    0, 0, 0, 0, 0,
    0, 9, 9, 9, 0,
    0, 9, 3, 9, 0,
    0, 9, 9, 9, 0,
    0, 0, 0, 0, 0
  };
  std::vector<uint8_t>             ocean(dem.size());
  std::vector<dephier::dh_label_t> labels(dem.size());
  std::vector<flowdir_t>           flowdirs(dem.size());
  ocean_from_edge(cview(dem, 5), view(ocean, 5), 0);
  CHECK(ocean[0]==1);
  CHECK(ocean[12]==0);

  auto hierarchy = depression_hierarchy(cview(dem, 5), cview(ocean, 5), view(labels, 5), view(flowdirs, 5));

  std::vector<double> wtd(dem.size(), 0);
  wtd[12] = 2;
  fill_spill_merge(cview(dem, 5), cview(labels, 5), cview(flowdirs, 5), hierarchy, view(wtd, 5));
  CHECK(wtd[12]==doctest::Approx(2));
  wtd[12] += 100;
  fill_spill_merge(cview(dem, 5), cview(labels, 5), cview(flowdirs, 5), hierarchy, view(wtd, 5));
  CHECK(wtd[12]==doctest::Approx(6));
}



TEST_CASE("Interface: Errors"){
  std::vector<double> dem(20, 1.0);
  std::vector<double> small(10);
  CHECK_THROWS_AS(fill_depressions(cview(dem, 5), view(small, 5)), std::invalid_argument);
  CHECK_THROWS_AS(fill_depressions(GridView<const double>{nullptr, 5, 4}, view(dem, 5)), std::invalid_argument);
  dem[7] = std::numeric_limits<double>::quiet_NaN();
  CHECK_THROWS_AS(has_depressions(cview(dem, 5)), std::invalid_argument);
  CHECK_NOTHROW(has_depressions(cview(dem, 5), dem[7]));
}



TEST_CASE("Every filling algorithm agrees regardless of the value of NoData"){
  std::mt19937 rng(1234);
  for(int trial=0;trial<200;trial++){
    const int width   = 3+rng()%40;
    const int height  = 3+rng()%40;
    const int relief  = 2+rng()%30;
    const int missing = (trial%4==0) ? 0 : rng()%50;

    std::vector<int> original(width*height);
    std::vector<bool> valid(width*height);
    for(size_t i=0;i<original.size();i++){
      original[i] = rng()%relief;
      valid[i]    = static_cast<int>(rng()%100)>=missing;
    }

    std::vector<int> reference;
    for(const int no_data: {-9999, 9999}){
      const auto run = [&](const char *name, auto algorithm){
        Array2D<int> dem(width, height);
        dem.setNoData(no_data);
        for(size_t i=0;i<original.size();i++)
          dem(i) = valid[i] ? original[i] : no_data;
        algorithm(dem);

        bool no_data_intact = true;
        std::vector<int> result(original.size());
        for(size_t i=0;i<original.size();i++){
          no_data_intact = no_data_intact && (dem.isNoData(i)==!valid[i]);
          result[i]      = valid[i] ? dem(i) : 0;
        }
        INFO(name);
        CHECK(no_data_intact);
        if(reference.empty())
          reference = result;
        CHECK((result==reference));
        CHECK(!HasDepressions<Topology::D8>(dem));
      };
      run("Original", [](auto &dem){ PriorityFlood_Original  <Topology::D8>(dem); });
      run("Improved", [](auto &dem){ PriorityFlood_Barnes2014<Topology::D8>(dem); });
      run("Zhou",     [](auto &dem){ PriorityFlood_Zhou2016(dem); });
      run("Wei",      [](auto &dem){ PriorityFlood_Wei2018 (dem); });
      run("Limited",  [](auto &dem){ PriorityFlood_Barnes2014_max_dep<Topology::D8>(dem, 1000000); });
      run("Labels",   [](auto &dem){ Array2D<int32_t> labels; PriorityFloodWatersheds_Barnes2014<Topology::D8>(dem, labels, true); });
    }
  }
}
