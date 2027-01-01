//The algorithms are verified against independent references by the Python tests
//(wrappers/pyrichdem/tests), which use this same interface. The tests here cover
//using it from C++ and algorithms which it doesn't expose.
#include "doctest.h"

#include <richdem/depressions/barnes2014.hpp>
#include <richdem/depressions/depressions.hpp>
#include <richdem/depressions/lindsay2016.hpp>
#include <richdem/depressions/wei2018.hpp>
#include <richdem/depressions/zhou2016.hpp>
#include <richdem/flats/flats.hpp>
#include <richdem/flowmet/d8_flowdirs.hpp>
#include <richdem/flowmet/ocallaghan1984.hpp>
#include <richdem/interface.hpp>

#include <cmath>
#include <limits>
#include <numbers>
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
    dem.set_no_data(no_data);
    for(int i=0;i<width*height;i++)
      dem(i) = gen()%10==0 ? no_data : T(gen()%20);

    //Breaching everything leaves nothing to fill
    auto complete = dem;
    complete_breaching_lindsay2016<Topology::D8>(complete);
    CHECK(!has_depressions_barnes2014<Topology::D8>(complete));

    //A limit which is never exceeded has no effect
    auto selective = dem;
    selective_breaching_lindsay2016<Topology::D8>(selective, width*height, 20);
    CHECK(selective==complete);

    //No cell is lowered by more than the limit
    selective = dem;
    selective_breaching_lindsay2016<Topology::D8>(selective, width*height, 3);
    for(int i=0;i<width*height;i++)
      if(!dem.is_no_data(i)){
        CHECK(dem(i)-selective(i)<=3);
      }

    //The same goes for constrained breaching
    auto constrained = dem;
    constrained_breaching_lindsay2016<Topology::D8>(constrained, width*height, 20);
    CHECK(constrained==complete);
    constrained = dem;
    constrained_breaching_lindsay2016<Topology::D8>(constrained, 1+gen()%5, 3);
    for(int i=0;i<width*height;i++){
      if(!dem.is_no_data(i)){
        CHECK(dem(i)-constrained(i)<=3);
      }
    }

    //Filling what remains never raises cells above where filling alone would
    auto filled = dem;
    fill_depressions_in_place<Topology::D8>(filled);
    fill_depressions_in_place<Topology::D8>(constrained);
    for(int i=0;i<width*height;i++){
      if(!dem.is_no_data(i)){
        CHECK(constrained(i)<=filled(i));
      }
    }
  }
}



TEST_CASE("Flow directions drain flats regardless of the value of NoData"){
  std::mt19937 gen(8);
  for(int rep=0;rep<200;rep++){
    const int width  = 3+gen()%20;
    const int height = 3+gen()%20;
    Array2D<double> dem(width, height, 0);
    dem.set_no_data(NAN);
    for(int i=0;i<width*height;i++)
      dem(i) = gen()%10==0 ? NAN : gen()%5;
    fill_depressions_in_place<Topology::D8>(dem);

    Array2D<d8_flowdir_t> expected;
    for(const double no_data: {-9999., 9999., static_cast<double>(NAN)}){
      auto filled = dem;
      filled.set_no_data(no_data);
      for(int i=0;i<width*height;i++)
        if(dem.is_no_data(i)){
          filled(i) = no_data;
        }
      Array2D<d8_flowdir_t> flowdirs;
      resolve_flats_flowdirs(filled, flowdirs);
      if(no_data==-9999){
        expected = flowdirs;
      }
      CHECK(flowdirs==expected);
      for(int y=0;y<height;y++)
      for(int x=0;x<width;x++){
        //Follow the flow until it leaves the DEM
        int cx=x, cy=y, steps=0;
        while(filled.in_grid(cx,cy) && !filled.is_no_data(cx,cy) && flowdirs(cx,cy)!=NO_FLOW && steps<=width*height){
          const int n = flowdirs(cx,cy);
          cx += d8x[n];
          cy += d8y[n];
          steps++;
        }
        CHECK((!filled.in_grid(cx,cy) || filled.is_no_data(cx,cy)));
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



TEST_CASE("Interface: Accumulating into the memory which holds the D8 flow directions"){
  std::vector<double> grid = {255, 0};
  flow_accumulation_from_d8(cview(grid, 2), view(grid, 2), 255);
  CHECK(grid[0]==ACCUM_NO_DATA);
  CHECK(grid[1]==1);
}



TEST_CASE("Interface: Unusual flow proportions"){
  const auto nan = std::numeric_limits<float>::quiet_NaN();
  const auto inf = std::numeric_limits<float>::infinity();
  std::vector<float>  props(9*4*3, NO_FLOW_GEN);
  std::vector<double> accum(4*3);
  CHECK_NOTHROW(check_flow_proportions(props.data(), 4, 3));

  SUBCASE("NaN on the edge doesn't direct flow off of the grid"){
    std::fill(props.begin(), props.end(), nan);
    flow_accumulation(props.data(), view(accum, 4));
    CHECK(accum==std::vector<double>(4*3, 1));
    CHECK_THROWS_AS(check_flow_proportions(props.data(), 4, 3), std::invalid_argument);
  }

  SUBCASE("Infinity"){
    props[9*5+3] = inf;
    CHECK_THROWS_AS(check_flow_proportions(props.data(), 4, 3), std::invalid_argument);
  }

  SUBCASE("Flow off of the grid"){
    props[9*0+1] = 1;
    CHECK_THROWS_AS(flow_accumulation(props.data(), view(accum, 4)), std::invalid_argument);
  }

  SUBCASE("A loop"){
    props[9*5+5] = 1; //Two interior cells which flow into each other
    props[9*6+1] = 1;
    CHECK_THROWS_AS(flow_accumulation(props.data(), view(accum, 4)), std::invalid_argument);
  }

  SUBCASE("More flow leaves a cell than enters it"){
    props[9*5+3] = 0.75;
    props[9*5+7] = 0.75;
    CHECK_THROWS_AS(check_flow_proportions(props.data(), 4, 3), std::invalid_argument);
  }
}



TEST_CASE("Flow directions and flow proportions drain cells to the same neighbours"){
  std::mt19937 gen(12);
  for(int rep=0;rep<200;rep++){
    const int width  = 3+gen()%20;
    const int height = 3+gen()%20;
    Array2D<double> dem(width, height, 0);
    dem.set_no_data(-1);
    for(int i=0;i<width*height;i++)
      dem(i) = gen()%10==0 ? -1 : gen()%50;

    Array2D<d8_flowdir_t> flowdirs;
    d8_flow_directions(dem, flowdirs);
    std::vector<float> props(9*width*height);
    fm_d8(dem, props.data());

    for(int y=1;y<height-1;y++)
    for(int x=1;x<width-1;x++){
      const float *const p = &props[9*(y*width+x)];
      if(dem.is_no_data(x,y)){
        CHECK(p[0]==NO_DATA_GEN);
        continue;
      }
      for(int n=1;n<=8;n++)
        CHECK((p[n]>0)==(flowdirs(x,y)==n));
    }
  }
}



TEST_CASE_TEMPLATE("Small differences between large integers", T, int64_t, uint64_t){
  //double can't tell these apart
  const T high = (T(1)<<53)+1;
  const T low  = (T(1)<<53);
  std::vector<T> dem(9, high);
  dem[5] = low;
  std::vector<float> props(9*9);

  const auto flows_east = [&](){ return props[9*4]==HAS_FLOW_GEN && props[9*4+5]==1; };
  flow_proportions_dinf(cview(dem, 3), props.data());
  CHECK(flows_east());
  flow_proportions_d8(cview(dem, 3), props.data());
  CHECK(flows_east());
  flow_proportions_rho8(cview(dem, 3), props.data());
  CHECK(flows_east());

  std::vector<float> out(9);
  slope(cview(dem, 3), view(out, 3));
  CHECK(out[4]==0.25f);
  aspect(cview(dem, 3), view(out, 3));
  CHECK(out[4]==90);
}



TEST_CASE("Epsilon gradients never produce infinity"){
  const auto max = std::numeric_limits<double>::max();
  const std::vector<double> dem(5*5, max);
  std::vector<double> out(dem.size());
  CHECK_THROWS_AS(fill_depressions_epsilon(cview(dem, 5), view(out, 5)), std::invalid_argument);

  //The flat in the middle drains to the lower cell on the edge
  auto flat = dem;
  flat[2] = 0;
  CHECK_THROWS_AS(resolve_flats(cview(flat, 5), view(out, 5)), std::invalid_argument);
}



TEST_CASE("Interface: Least-cost flow directions and watersheds"){
  const uint8_t ND = 77;
  const std::vector<uint8_t> dem = {
    9, 9, 9, 9, ND,
    9, 1, 9, 9, 9,
    9, 9, 3, 2, 0,
    9, 9, 9, 9, 9
  };
  std::vector<uint8_t> flowdirs(dem.size());
  flow_directions_least_cost<uint8_t>(cview(dem, 5), view(flowdirs, 5), ND);
  CHECK(flowdirs[4]==FLOWDIR_NO_DATA);
  CHECK(flowdirs[6]==6);  //Climbs out of the pit
  CHECK(flowdirs[8]==4);  //Into NoData
  CHECK(flowdirs[12]==5);
  CHECK(flowdirs[14]==5); //Off of the grid

  std::vector<int32_t> labels(dem.size());
  const auto count = watersheds<uint8_t>(cview(dem, 5), view(labels, 5), ND);
  CHECK(labels[4]==WATERSHED_NO_DATA);
  CHECK(labels[6]==labels[14]);
  CHECK(count==*std::max_element(labels.begin(), labels.end()));
  CHECK(count==14); //13 cells on the edge and the one beside NoData
}



TEST_CASE("Interface: Upslope cells can be written over the targets"){
  const std::vector<int8_t> flowdirs = {5, 5, 0, 1, -1};
  std::vector<uint8_t> cells = {0, 0, 7, 0, 0};
  upslope_cells_from_d8<int8_t>(cview(flowdirs, 5), cview(cells, 5), view(cells, 5), -1);
  CHECK(cells==std::vector<uint8_t>{1, 1, 1, 1, 0});
}



TEST_CASE("Interface: Perimeter"){
  const std::vector<int> dem = {
    1,  1, 1,
    1, -1, 1,
    1,  1, 1,
    1,  1, 1
  };
  CHECK(perimeter(cview(dem, 3), {2, 5})==2*(3*2+4*5));
  CHECK(perimeter(cview(dem, 3), {2, 5}, -1)==2*(3*2+4*5)+2*(2+5));
}



TEST_CASE("Interface: Wetness and stream power can be written over the slopes"){
  const std::vector<double> accum = {4, ACCUM_NO_DATA, 4};
  std::vector<float> slopes = {0.5, 1, 0};
  stream_power_index(cview(accum, 3), cview(slopes, 3), view(slopes, 3), {3, 3});
  CHECK(slopes[0]==6);
  CHECK(std::isnan(slopes[1]));
  CHECK(slopes[2]==0);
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



TEST_CASE("Interface: Filling small depressions"){
  //Depressions of one and two cells
  const std::vector<int> dem = {
    9, 9, 9, 9, 9, 9,
    9, 1, 9, 2, 3, 9,
    9, 9, 9, 9, 9, 9
  };
  auto expected = dem;
  std::vector<int> out(dem.size());

  fill_small_depressions(cview(dem, 6), view(out, 6), 0);
  CHECK(out==expected);

  expected[7] = 9;
  fill_small_depressions(cview(dem, 6), view(out, 6), 1);
  CHECK(out==expected);

  fill_small_depressions(cview(dem, 6), view(out, 6), 2);
  CHECK(out==std::vector<int>(dem.size(), 9));
}



TEST_CASE("Interface: Small depressions which share an outlet are separate"){
  const std::vector<int> dem = {
    9, 9, 5, 9, 9,
    9, 1, 9, 1, 9,
    9, 9, 9, 9, 9
  };
  std::vector<int> out(dem.size());
  fill_small_depressions(cview(dem, 5), view(out, 5), 1);
  auto expected = dem;
  expected[6] = expected[8] = 5;
  CHECK(out==expected);

  //They're small and large
  const std::vector<int> uneven = {
    9, 9, 5, 9, 9, 9,
    9, 1, 9, 1, 1, 9,
    9, 9, 9, 9, 9, 9
  };
  out.resize(uneven.size());
  fill_small_depressions(cview(uneven, 6), view(out, 6), 1);
  expected    = uneven;
  expected[7] = 5;
  CHECK(out==expected);
}



TEST_CASE("Interface: Small depressions match those of filling everything"){
  std::mt19937_64 gen(77);
  for(int rep=0;rep<400;rep++){
    const int width  = 1+gen()%25;
    const int height = 1+gen()%25;
    const int levels = 2+gen()%12; //Few levels, so that depressions often share outlets
    const auto topology = gen()%2 ? Topology::D8 : Topology::D4;
    const uint64_t max_size = gen()%6;
    std::vector<int> dem(width*height);
    for(auto &z: dem)
      z = gen()%20==0 ? -1 : gen()%levels;

    std::vector<int> filled(dem.size());
    std::vector<int> out(dem.size());
    fill_depressions<int>(cview(dem, width), view(filled, width), -1, topology);
    fill_small_depressions<int>(cview(dem, width), view(out, width), max_size, -1, topology);

    //Depressions are connected sets of cells which are raised by filling
    auto expected = dem;
    std::vector<bool> visited(dem.size(), false);
    for(size_t start=0;start<dem.size();start++){
      if(visited[start] || filled[start]==dem[start]){
        continue;
      }
      std::vector<int> cells = {static_cast<int>(start)};
      visited[start] = true;
      for(size_t i=0;i<cells.size();i++){
        const int cx = cells[i]%width;
        const int cy = cells[i]/width;
        for(int y=std::max(cy-1,0);y<=std::min(cy+1,height-1);y++)
        for(int x=std::max(cx-1,0);x<=std::min(cx+1,width-1);x++){
          const int ni = y*width+x;
          if(topology==Topology::D4 && x!=cx && y!=cy){
            continue;
          }
          if(!visited[ni] && filled[ni]!=dem[ni]){
            visited[ni] = true;
            cells.push_back(ni);
          }
        }
      }
      if(cells.size()<=max_size){
        for(const auto c: cells)
          expected[c] = filled[c];
      }
    }
    REQUIRE(out==expected);
  }
}



TEST_CASE("Interface: Surface area of extreme elevations"){
  //Adding a constant doesn't change the area, even if elevations aren't representable as doubles
  const auto area = [](const int64_t base){
    std::vector<int64_t> dem;
    for(int i=0;i<9;i++)
      dem.push_back(base+i%3);
    return surface_area(cview(dem, 3), {1, 1}, 1);
  };
  CHECK(area(0)==doctest::Approx(11.3889).epsilon(1e-5));
  CHECK(area(int64_t(1)<<60)==area(0));
  CHECK(area(-(int64_t(1)<<62))==area(0));

  //The area of a spike is proportional to its height
  for(const double height: {1e9, 1e12, 1e18, 1e100}){
    std::vector<double> dem(9, 0);
    dem[4] = height;
    CHECK(surface_area(cview(dem, 3), {1, 1}, 1)/height==doctest::Approx(2+std::numbers::sqrt2).epsilon(1e-6));
  }

  //Raise an error rather than returning infinity
  std::vector<double> dem(9, 0);
  dem[4] = std::numeric_limits<double>::max();
  CHECK_THROWS_AS(surface_area(cview(dem, 3), {1, 1}, 1), std::invalid_argument);
}



TEST_CASE("Interface: Selective breaching"){
  //A channel consists of the bottom of the depression and the 5
  const std::vector<double> dem = {
    9, 9, 9, 9, 9,
    9, 2, 2, 5, 0,
    9, 9, 9, 9, 9
  };
  auto breached = dem;
  breached[8] = 2;
  std::vector<double> out(dem.size());

  breach_depressions_selective(cview(dem, 5), view(out, 5), 2, 3);
  CHECK(out==breached);
  breach_depressions_selective(cview(dem, 5), view(out, 5), 1, 3); //Too long
  CHECK(out==dem);
  breach_depressions_selective(cview(dem, 5), view(out, 5), 2, 2.9); //Too deep
  CHECK(out==dem);

  CHECK_THROWS_AS(breach_depressions_selective(cview(dem, 5), view(out, 5), 3, -1), std::invalid_argument);
}



TEST_CASE("Interface: D8 flow directions"){
  //The flat drains to the east. The largest value is NoData.
  const std::vector<uint8_t> dem = {
    9, 9, 9, 9,   9,
    9, 5, 5, 5,   1,
    9, 9, 9, 9, 255
  };
  std::vector<uint8_t> flowdirs(dem.size());
  flow_directions_d8(cview(dem, 5), view(flowdirs, 5), 255);
  CHECK(int(flowdirs[6])==5);
  CHECK(int(flowdirs[7])==5);
  CHECK(int(flowdirs[8])==6); //NoData comes before lower cells
  CHECK(int(flowdirs[14])==int(FLOWDIR_NO_DATA));

  //In-place
  auto in_place = dem;
  flow_directions_d8(cview(in_place, 5), view(in_place, 5), 255);
  CHECK(in_place==flowdirs);

  std::vector<double> accum(dem.size());
  flow_accumulation_from_d8(cview(flowdirs, 5), view(accum, 5), FLOWDIR_NO_DATA);
  CHECK(accum[14]==ACCUM_NO_DATA);
}



TEST_CASE("Interface: Surface area and perimeter"){
  const CellSize cell{2, 3};
  std::vector<float> dem(20, 7);
  CHECK(surface_area(cview(dem, 5), cell)==doctest::Approx(20*6));
  CHECK(perimeter(cview(dem, 5), cell)==doctest::Approx(2*(5*2+4*3)));

  //Removing an interior cell exposes its four sides
  dem[6] = -1;
  CHECK(surface_area(cview(dem, 5), cell, 1, -1)==doctest::Approx(19*6));
  CHECK(perimeter(cview(dem, 5), cell, -1)==doctest::Approx(2*(5*2+4*3)+2*(2+3)));

  //Cells on the edge of a plane are treated as though the outside were level, so
  //isolate the area of a single interior cell
  const auto plane = [](const int64_t width, const int64_t height, const double z_scale){
    std::vector<double> elevations(width*height);
    for(int64_t i=0;i<width*height;i++)
      elevations[i] = i%width;
    return surface_area(cview(elevations, width), {}, z_scale);
  };
  for(const double z_scale: {1., 2.}){
    const auto interior = plane(6,6,z_scale)+plane(5,5,z_scale)-plane(5,6,z_scale)-plane(6,5,z_scale);
    CHECK(interior==doctest::Approx(std::sqrt(1+z_scale*z_scale)));
  }

  CHECK_THROWS_AS(surface_area(cview(dem, 5), CellSize{0, 1}, 1, -1), std::invalid_argument);
  CHECK_THROWS_AS(perimeter(cview(dem, 5), CellSize{1, -1}, -1), std::invalid_argument);
}



TEST_CASE("Interface: Small curvatures aren't lost beside large ones"){
  const auto check = [](const auto elevation, const double low, const double high){
    std::vector<int64_t> dem;
    for(int64_t y=-1;y<=1;y++)
    for(int64_t x=-1;x<=1;x++)
      dem.push_back(elevation(x,y));
    std::vector<float> minimum(9), maximum(9);
    minimum_curvature(cview(dem, 3), view(minimum, 3));
    maximum_curvature(cview(dem, 3), view(maximum, 3));
    CHECK(minimum[4]==static_cast<float>(low));
    CHECK(maximum[4]==static_cast<float>(high));
  };
  constexpr int64_t K = 1'000'000'000'000'000'000;
  for(const int64_t small: {-1, 1}){
    check([&](int64_t x, int64_t y){ return  K*x*x+small*y*y; }, -200.*K, -200.*small);
    check([&](int64_t x, int64_t y){ return -K*x*x+small*y*y; }, -200.*small, 200.*K);
    //The same at 45 degrees, for which the second derivatives are 4M and 4*small
    constexpr int64_t M = int64_t(1)<<50;
    check([&](int64_t x, int64_t y){ return  M*(x+y)*(x+y)+small*(x-y)*(x-y); }, -400.*M, -400.*small);
    check([&](int64_t x, int64_t y){ return -M*(x+y)*(x+y)+small*(x-y)*(x-y); }, -400.*small, 400.*M);
  }

  //At 45 degrees, doubles can't hold the sum of these. All that can be expected is that the
  //error is small beside the larger curvature.
  std::vector<int64_t> dem;
  for(int64_t y=-1;y<=1;y++)
  for(int64_t x=-1;x<=1;x++)
    dem.push_back(K*(x+y)*(x+y)+(x-y)*(x-y));
  std::vector<float> minimum(9), maximum(9);
  minimum_curvature(cview(dem, 3), view(minimum, 3));
  maximum_curvature(cview(dem, 3), view(maximum, 3));
  CHECK(minimum[4]==static_cast<float>(-400.*K));
  CHECK(std::abs(maximum[4]+400)<1e-15*400*K);
}



TEST_CASE("Interface: D8 directions and equivalent proportions accumulate the same flow"){
  std::mt19937 gen(7);
  int loops = 0;
  for(int rep=0;rep<500;rep++){
    const int width  = 1+gen()%8;
    const int height = 1+gen()%8;
    const int size   = width*height;
    const bool loopy = gen()%2; //Whether cells can flow in any direction or only up and left
    std::vector<uint8_t> dirs(size);
    std::vector<float>   props(9*size, 0);
    std::vector<double>  weights(size);
    for(int i=0;i<size;i++){
      weights[i] = gen()%10; //Integers, so that sums are exact
      dirs[i]    = gen()%8==0 ? 255 : gen()%(loopy ? 9 : 5);
      //Unlike D8 directions, proportions don't let cells on the edge direct flow
      const bool edge = i%width==0 || i%width==width-1 || i/width==0 || i/width==height-1;
      if(edge && dirs[i]!=255){
        dirs[i] = NO_FLOW;
      }
    }
    for(int i=0;i<size;i++){
      const int n = dirs[i];
      if(n==255){
        for(int j=0;j<9;j++)
          props[9*i+j] = NO_DATA_GEN;
        continue;
      }
      if(n==NO_FLOW){
        props[9*i] = NO_FLOW_GEN;
      } else {
        props[9*i]   = HAS_FLOW_GEN;
        props[9*i+n] = 1;
      }
    }

    std::vector<double> from_dirs(size), from_props(size);
    bool dirs_loop = false, props_loop = false;
    try {
      flow_accumulation_from_d8<uint8_t>(cview(dirs, width), view(from_dirs, width), 255, cview(weights, width));
    } catch(const std::invalid_argument&){ dirs_loop = true; }
    try {
      flow_accumulation(props.data(), view(from_props, width), cview(weights, width));
    } catch(const std::invalid_argument&){ props_loop = true; }
    CHECK(dirs_loop==props_loop);
    CHECK(!(dirs_loop && !loopy));
    if(!dirs_loop){
      CHECK(from_dirs==from_props);
    }
    loops += dirs_loop;
  }
  CHECK(loops>0);
}



TEST_CASE("Interface: Terrain attributes can be written over the elevations"){
  std::mt19937 gen(5);
  std::vector<float> dem(30*20);
  for(auto &z: dem)
    z = gen()%10==0 ? -9999 : gen()%100;

  using Attribute = void(*)(GridView<const float>, GridView<float>, double, NoData<float>);
  const std::vector<Attribute> attributes = {
    [](auto in, auto out, double cell, auto nd){ slope<float> (in, out, {cell, cell}, nd); },
    [](auto in, auto out, double cell, auto nd){ aspect<float>(in, out, {cell, cell}, nd); },
    curvature<float>, planform_curvature<float>, profile_curvature<float>, minimum_curvature<float>, maximum_curvature<float>
  };
  for(const auto attribute: attributes){
    std::vector<float> out(dem.size());
    attribute(cview(dem, 30), view(out, 30), 2, -9999);
    auto in_place = dem;
    attribute(cview(in_place, 30), view(in_place, 30), 2, -9999);
    bool same = true;
    for(size_t i=0;i<dem.size();i++)
      same = same && (out[i]==in_place[i] || (std::isnan(out[i]) && std::isnan(in_place[i])));
    CHECK(same);
  }
}



TEST_CASE("Interface: Elevations survive errors when working in place"){
  constexpr float inf = std::numeric_limits<float>::infinity();
  constexpr float max = std::numeric_limits<float>::max();

  std::vector<float> dem = {9,9,9, 9,-1,9, 9,inf,9}; //Infinity isn't allowed
  auto original = dem;
  CHECK_THROWS_AS(fill_depressions(cview(dem, 3), view(dem, 3), -1.f), std::invalid_argument);
  CHECK(dem==original);

  dem      = {max,max,max,max, max,1,1,max, max,max,max,-1}; //Too high for a gradient
  original = dem;
  CHECK_THROWS(fill_depressions_epsilon(cview(dem, 4), view(dem, 4), -1.f, Topology::D4));
  CHECK(dem==original);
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
        dem.set_no_data(no_data);
        for(size_t i=0;i<original.size();i++)
          dem(i) = valid[i] ? original[i] : no_data;
        algorithm(dem);

        bool no_data_intact = true;
        std::vector<int> result(original.size());
        for(size_t i=0;i<original.size();i++){
          no_data_intact = no_data_intact && (dem.is_no_data(i)==!valid[i]);
          result[i]      = valid[i] ? dem(i) : 0;
        }
        INFO(name);
        CHECK(no_data_intact);
        if(reference.empty()){
          reference = result;
        }
        CHECK((result==reference));
        CHECK(!has_depressions_barnes2014<Topology::D8>(dem));
      };
      run("Original", [](auto &dem){ priority_flood_original  <Topology::D8>(dem); });
      run("Improved", [](auto &dem){ priority_flood_barnes2014<Topology::D8>(dem); });
      run("Zhou",     [](auto &dem){ priority_flood_zhou2016(dem); });
      run("Wei",      [](auto &dem){ priority_flood_wei2018 (dem); });
      run("Limited",  [](auto &dem){ priority_flood_barnes2014_max_dep<Topology::D8>(dem, 1000000); });
    }
  }
}
