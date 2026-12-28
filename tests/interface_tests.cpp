//The algorithms are verified against independent references by the Python tests
//(wrappers/pyrichdem/tests), which use this same interface. The tests here cover
//using it from C++ and algorithms which it doesn't expose.
#include "doctest.h"

#include <richdem/depressions/Barnes2014.hpp>
#include <richdem/depressions/Wei2018.hpp>
#include <richdem/depressions/Zhou2016.hpp>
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
  std::vector<int>    idem(20, 1);
  CHECK_THROWS_AS(fill_depressions(cview(dem, 5), view(small, 5)), std::invalid_argument);
  CHECK_THROWS_AS(fill_depressions(GridView<const double>{nullptr, 5, 4}, view(dem, 5)), std::invalid_argument);
  CHECK_THROWS_AS(fill_depressions(cview(idem, 5), view(idem, 5), std::nullopt, Topology::D8, true), std::invalid_argument);
  CHECK_THROWS_AS(resolve_flats(cview(idem, 5), view(idem, 5)), std::invalid_argument);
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
