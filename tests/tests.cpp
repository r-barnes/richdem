#include "doctest.h"

#include <richdem/common/constants.hpp>
#include <richdem/common/array2d.hpp>
#include <richdem/interface.hpp>
#include <richdem/io/raster.hpp>
#include <richdem/misc/misc_methods.hpp>
#include <richdem/richdem.hpp>
#include <richdem/terrain_generation.hpp>

#include <ogr_spatialref.h>

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <limits>
#include <queue>
#include <vector>

namespace fs = std::filesystem;
using namespace richdem;

template<class T>
Array2D<T> load_grid(const std::string &filename){
  return read_raster<T>(filename).grid;
}

TEST_CASE("ManagedVector Construction"){
  auto test_func = [](){ManagedVector<int> vec(30,5); return vec;};

  ManagedVector<int>   vec(30,4);
  ManagedVector<float> vecfl(30,4.5);

  auto vec2 = vec;
  auto vec3(vec);
  auto vec4 = test_func();

  vec2 = vecfl;
}

TEST_CASE("ManagedVector Resizing"){
  std::vector<int> datavec(30,4);

  ManagedVector<int> mvec(datavec.data(), 30);

  REQUIRE_THROWS(mvec.resize(40));
  REQUIRE_THROWS(mvec.resize(10));
  REQUIRE_NOTHROW(mvec.resize(30));
}

TEST_CASE("Reading part of a raster"){
  const std::string name = "richdem_window_test.tif";
  Array2D<int16_t> grid(7, 5);
  for(auto i=grid.i0();i<grid.size();i++)
    grid(i) = i;
  grid.set_no_data(3);
  RasterMetadata meta;
  meta.geotransform = std::array<double,6>{{100, 2, 0.5, 900, 0.25, -3}};
  write_raster(name, grid, meta, "test");

  const auto part = read_raster<int16_t>(name, RasterWindow{2, 1, 4, 3});
  REQUIRE(part.grid.width()==4);
  REQUIRE(part.grid.height()==3);
  CHECK(part.grid.no_data()==3);
  for(int y=0;y<3;y++)
  for(int x=0;x<4;x++)
    CHECK(part.grid(x,y)==grid(x+2,y+1));
  CHECK(*part.meta.geotransform==std::array<double,6>{{104.5, 2, 0.5, 897.5, 0.25, -3}});

  CHECK_THROWS(read_raster<int16_t>(name, RasterWindow{4, 0, 4, 1}));
  CHECK_THROWS(read_raster<int16_t>(name, RasterWindow{0, 5, 1, 1}));
  CHECK_THROWS(read_raster<int16_t>(name, RasterWindow{-1, 0, 1, 1}));
  std::remove(name.c_str());
}

TEST_CASE("Metadata passes from input rasters to output rasters"){
  const auto in_name  = (fs::temp_directory_path() / "richdem_meta_in.tif").string();
  const auto out_name = (fs::temp_directory_path() / "richdem_meta_out.tif").string();

  //A rotated geotransform for which the cells are 5x10
  RasterMetadata meta;
  meta.geotransform = std::array<double,6>{{100,3,-8,200,4,6}};
  meta.tags         = {{"SOURCE","survey=7"}};
  {
    OGRSpatialReference srs;
    srs.importFromEPSG(26915);
    char *wkt = nullptr;
    srs.exportToWkt(&wkt);
    meta.projection = wkt;
    CPLFree(wkt);
  }

  Array2D<int16_t> grid = {{1,2,3},{4,-7,6}};
  grid.set_no_data(-7);
  write_raster(in_name, grid, meta, "first command");

  const auto first = read_raster<int16_t>(in_name);
  CHECK(first.grid==grid);
  CHECK(first.grid.no_data()==-7);

  //The output of a tool usually has a different type than its input
  Array2D<double> result(first.grid, 0.5);
  result.clear_no_data();
  write_raster(out_name, result, first.meta, "second command");

  const auto info = read_raster_info(out_name);
  CHECK(info.width==3);
  CHECK(info.height==2);
  CHECK(info.dtype==GDT_Float64);
  CHECK(!info.no_data.has_value());
  CHECK(info.meta.geotransform==meta.geotransform);
  CHECK(info.meta.cell_size().x==doctest::Approx(5));
  CHECK(info.meta.cell_size().y==doctest::Approx(10));
  CHECK(info.meta.projection.find("26915")!=std::string::npos);
  CHECK(info.meta.tags.at("SOURCE")=="survey=7");

  const auto &history = info.meta.tags.at(PROCESSING_HISTORY_TAG);
  CHECK(std::count(history.begin(), history.end(), '\n')==1);
  CHECK(history.find("first command")<history.find("second command"));

  CHECK_THROWS(read_raster<float>("this_file_does_not_exist.tif"));
  CHECK_THROWS(write_raster("/this/path/does/not/exist.tif", result, meta, ""));

  fs::remove(in_name);
  fs::remove(out_name);
}

TEST_CASE("Rasters without georeferencing"){
  const auto name = (fs::temp_directory_path() / "richdem_no_meta.tif").string();
  write_raster(name, Array2D<float>{{1,2},{3,4}}, {}, "command");
  const auto info = read_raster_info(name);
  CHECK(!info.meta.geotransform.has_value());
  CHECK(info.meta.projection.empty());
  CHECK(info.meta.cell_size().area()==1);
  fs::remove(name);
}

TEST_CASE("Copying, moving, and overwriting wrapped memory"){
  std::vector<int> mem(6,4);
  {
    Array2D<int> wrapped(mem.data(), 3, 2);
    Array2D<int> copy = wrapped;
    copy(0,0) = 9;
    CHECK(wrapped.owned()==false);
    CHECK(copy.owned());
    CHECK(mem[0]==4);
    wrapped = copy; //Must neither free nor alter the wrapped memory
    CHECK(wrapped.owned());
  }
  CHECK(mem==std::vector<int>(6,4));
}

TEST_CASE("NoData"){
  const float nan = std::numeric_limits<float>::quiet_NaN();
  Array2D<float> arr = {{1,-9999,nan},{nan,2,3}};

  arr.set_no_data(-9999);
  CHECK(arr.is_no_data(1,0));
  CHECK(!arr.is_no_data(2,0));
  CHECK(arr.num_data_cells()==5);

  arr.set_no_data(nan);
  CHECK(!arr.is_no_data(1,0));
  CHECK(arr.is_no_data(2,0));
  CHECK(arr.num_data_cells()==4);
  CHECK(arr==Array2D<float>(arr));

  arr.clear_no_data();
  CHECK(arr.num_data_cells()==6);
}

TEST_CASE("NoData values are only used if the cells can hold them"){
  const double nan = std::numeric_limits<double>::quiet_NaN();
  const double inf = std::numeric_limits<double>::infinity();

  CHECK(*to_no_data<uint8_t>(255)==255);
  CHECK(!to_no_data<uint8_t>(256));
  CHECK(!to_no_data<uint8_t>(-1));
  CHECK(!to_no_data<int16_t>(1.5));
  CHECK(!to_no_data<int32_t>(nan));
  CHECK(!to_no_data<int32_t>(inf));
  CHECK(!to_no_data<int32_t>(-inf));

  //As doubles, the greatest 64-bit integers round up to a value which is out of range
  CHECK(*to_no_data<int64_t>(-std::pow(2., 63))==std::numeric_limits<int64_t>::min());
  CHECK(!to_no_data<int64_t>(std::pow(2., 63)));
  CHECK(!to_no_data<uint64_t>(std::pow(2., 64)));

  const auto most = std::numeric_limits<float>::max();
  CHECK(std::isnan(*to_no_data<float>(nan)));
  CHECK(*to_no_data<float>(-inf)==-inf);
  CHECK(*to_no_data<float>(-9999.9)==-9999.9f);
  CHECK(*to_no_data<float>(most)==most);
  CHECK(*to_no_data<float>(-3.40282347e+38)==-most); //Slightly out of range
  CHECK(!to_no_data<float>(1e300));
  CHECK(*to_no_data<double>(1e300)==1e300);
}



TEST_CASE("NoData is recognized when a raster's cells are converted to another type"){
  const auto name = (fs::temp_directory_path() / "richdem_no_data_types.tif").string();
  for(const float no_data: {-9999.9f, -std::numeric_limits<float>::max(), std::numeric_limits<float>::quiet_NaN()}){
    Array2D<float> grid = {{1, no_data}, {3, 4}};
    grid.set_no_data(no_data);
    write_raster(name, grid, {}, "");
    const auto as_double = read_raster<double>(name).grid;
    CHECK(as_double.is_no_data(1,0));
    CHECK(as_double.num_data_cells()==3);
  }
  fs::remove(name);
}



TEST_CASE_TEMPLATE("Counting and replacing NoData", T, float, double, int32_t, uint8_t){
  const T no_data = std::is_floating_point_v<T> ? std::numeric_limits<T>::quiet_NaN() : T(99);
  Array2D<T> grid = {{1, no_data}, {no_data, 4}};
  grid.set_no_data(no_data);
  CHECK(grid.countval(no_data)==2);
  CHECK(grid.min()==1);
  CHECK(grid.max()==4);
  grid.replace(no_data, 7);
  CHECK(grid.countval(no_data)==0);
  CHECK(grid.countval(7)==2);
}



TEST_CASE_TEMPLATE("Flow accumulation is the same for every type", T, int32_t, int64_t, float, double){
  //Each cell flows to the right and the last is NoData
  std::vector<float> props(9*4, 0.f);
  for(int i=0;i<3;i++){
    props[9*i+5] = 1;
  }
  props[9*3] = NO_DATA_GEN;

  Array2D<T> accum(4, 1, 1);
  flow_accumulation_in_place(props.data(), accum);
  CHECK(accum==[](){ Array2D<T> ret = {{1, 2, 3, ACCUM_NO_DATA}}; ret.set_no_data(ACCUM_NO_DATA); return ret; }());

  //Negative flow could be mistaken for NoData, but NoData cells don't generate any
  accum = Array2D<T>(4, 1, 1);
  accum(3) = -5;
  flow_accumulation_in_place(props.data(), accum);
  CHECK(accum(2)==3);
  CHECK(accum(3)==ACCUM_NO_DATA);
  accum = Array2D<T>(4, 1, 1);
  accum(1) = -1;
  CHECK_THROWS_AS(flow_accumulation_in_place(props.data(), accum), std::invalid_argument);

  //This integer isn't representable as a float
  if constexpr(!std::is_same_v<T, float>){
    accum = Array2D<T>(4, 1, 0);
    accum(0) = (1<<24)+1;
    flow_accumulation_in_place(props.data(), accum);
    CHECK(accum(2)==(1<<24)+1);
  }
}



TEST_CASE("Flipping and transposing"){
  Array2D<int> odd  = {{1,2,3},{4,5,6}};
  Array2D<int> even = {{1,2,3,4},{5,6,7,8}};

  auto t = odd;  t.flip_horz();  CHECK(t==Array2D<int>{{3,2,1},{6,5,4}});
  t      = even; t.flip_horz();  CHECK(t==Array2D<int>{{4,3,2,1},{8,7,6,5}});
  t      = odd;  t.flip_vert();  CHECK(t==Array2D<int>{{4,5,6},{1,2,3}});
  t      = odd;  t.transpose(); CHECK(t==Array2D<int>{{1,4},{2,5},{3,6}});
}

TEST_CASE( "Array2D works" ) {

  SUBCASE( "A 7x11 Array2D<float>" ) {
    Array2D<float> arr(7,11);

    REQUIRE( arr.width()  == 7  );
    REQUIRE( arr.height() == 11 );
    REQUIRE( arr.size()   == 77 );

    /*
      0   1  2  3 4   5  6
      7   8  9 10 11 12 13
      14 15 16 17 18 19 20
    */

    //When using OpenMP, Clang 18 can't compile checks of structured bindings
    const auto first = arr.i_to_xy(0);
    REQUIRE( first.first ==0 );
    REQUIRE( first.second==0 );

    const auto last = arr.i_to_xy(arr.size()-1);
    REQUIRE( last.first ==arr.width()-1  );
    REQUIRE( last.second==arr.height()-1 );

    REQUIRE( arr.xy_to_i(2,1)==9  );
    REQUIRE( arr.xy_to_i(6,2)==20 );

    int val = 0;
    for(int y=0;y<arr.height();y++)
    for(int x=0;x<arr.width();x++)
        arr(x,y) = val++;

    REQUIRE(arr(2,1)==9);
    REQUIRE(arr(6,2)==20);
    REQUIRE(arr(0,0)==0);
            }

  SUBCASE("Resize test"){
    Array2D<float> arr;
    arr.resize(3,5,4);
    REQUIRE( arr.width()  == 3  );
    REQUIRE( arr.height() == 5  );
    REQUIRE( arr.size()   == 15 );

    REQUIRE( arr(2,1)==4 );
    REQUIRE( arr(2,2)==4 );
    REQUIRE( arr(0,0)==4 );
            }

  SUBCASE("Neighbours by displacement"){
    const Array2D<int> arr(3, 2);
    constexpr auto lowest  = std::numeric_limits<int64_t>::lowest();
    constexpr auto highest = std::numeric_limits<int64_t>::max();
    for(int y=0;y<2;y++)
    for(int x=0;x<3;x++){
      const auto i = arr.xy_to_i(x,y);
      for(int dy=-3;dy<=3;dy++)
      for(int dx=-4;dx<=4;dx++)
        CHECK(arr.n_to_i(i,dx,dy)==(arr.in_grid(x+dx,y+dy) ? arr.xy_to_i(x+dx,y+dy) : arr.NO_I));
      for(const auto far: {lowest, highest}){
        CHECK(arr.n_to_i(i,far,0)==arr.NO_I);
        CHECK(arr.n_to_i(i,0,far)==arr.NO_I);
      }
    }
  }

  SUBCASE("Invalid dimensions"){
    const int64_t too_wide = int64_t{1}<<31;
    //Would be 1 if truncated to 32 bits
    const int64_t wraps    = (int64_t{1}<<32)+1;

    CHECK_THROWS_AS(Array2D<uint8_t>(-1, 5),          std::invalid_argument);
    CHECK_THROWS_AS(Array2D<uint8_t>(5, -1),          std::invalid_argument);
    CHECK_THROWS_AS(Array2D<uint8_t>(-5, -5),         std::invalid_argument);
    CHECK_THROWS_AS(Array2D<uint8_t>(too_wide, 1),    std::invalid_argument);
    CHECK_THROWS_AS(Array2D<uint8_t>(1, too_wide),    std::invalid_argument);
    CHECK_THROWS_AS(Array2D<uint8_t>(wraps, 1),       std::invalid_argument);
    //Each dimension is fine, but there would be more cells than addresses
    CHECK_THROWS_AS(Array2D<uint8_t>(65536, 65536),   std::invalid_argument);

    uint8_t cell = 3;
    CHECK_THROWS_AS(Array2D<uint8_t>(&cell, 0, 1),     std::invalid_argument);
    CHECK_THROWS_AS(Array2D<uint8_t>(&cell, 1, -1),    std::invalid_argument);
    CHECK_THROWS_AS(Array2D<uint8_t>(&cell, wraps, 1), std::invalid_argument);

    //Failures leave the raster as it was
    Array2D<int> arr = {{1,2},{3,4}};
    CHECK_THROWS_AS(arr.resize(-1, 2),        std::invalid_argument);
    CHECK_THROWS_AS(arr.expand(-1, 2, 0),     std::invalid_argument);
    CHECK_THROWS_AS(arr.expand(wraps, 2, 0),  std::invalid_argument);
    CHECK_THROWS(arr.expand(1, 2, 0));
    CHECK(arr==Array2D<int>{{1,2},{3,4}});

    arr.expand(3, 3, 9);
    CHECK(arr==Array2D<int>{{1,2,9},{3,4,9},{9,9,9}});

    //Empty rasters are allowed
    CHECK(Array2D<int>(0, 0).size()==0);
  }

  SUBCASE("Copy test"){
    Array2D<float> arr0(3,5,4);
    auto arr1 = arr0;
    auto arr2 = arr0;
    auto arr3 = arr0;
    auto arr4 = arr0;
    auto arr5 = arr0;
            }

  SUBCASE("Clear"){
    Array2D<float> arr0(3,5,2);
    auto arr1 = arr0;
    arr0.clear();
  }

  SUBCASE("Initializer list construction"){
    const Array2D<float> arr = {
      { 1, 2, 3},
      { 4, 5, 6},
      { 7, 8, 9},
      {10,11,12}
    };
    CHECK(arr.width()==3);
    CHECK(arr.height()==4);
    CHECK(arr(0,0)==1);
    CHECK(arr(2,0)==3);
    CHECK(arr(0,2)==7);
    CHECK(arr(2,3)==12);
  }
}


TEST_CASE("Checking flow accumulation") {
  for(auto p: fs::directory_iterator("flow_accum")){
    fs::path this_path = p.path();
    if(this_path.extension()==".d8"){
        auto fds = load_grid<d8_flowdir_t>(this_path.string());
        auto   correct_ans = load_grid<int32_t>(this_path.replace_extension("out").string());
        std::vector<double> my_ans(fds.size());
        flow_accumulation_from_d8<d8_flowdir_t>(
          {fds.data(), fds.width(), fds.height()}, {my_ans.data(), fds.width(), fds.height()}, fds.no_data()
        );
        for(size_t i=0;i<my_ans.size();i++){
          if(correct_ans.is_no_data(i)){
            CHECK(my_ans[i]==ACCUM_NO_DATA);
          } else {
            CHECK(my_ans[i]==correct_ans(i));
          }
        }
      }
    }
  }





TEST_CASE("Checking GridCellZk_pq") {
  GridCellZk_low_pq<int> pq;

  SUBCASE("Testing Elevation Ordering"){
    pq.emplace(0,0,0);
    pq.emplace(1,0,1);
    pq.emplace(2,0,2);
    pq.emplace(3,0,3);
    REQUIRE(pq.top().x==0); pq.pop();
    REQUIRE(pq.top().x==1); pq.pop();
    REQUIRE(pq.top().x==2); pq.pop();
    REQUIRE(pq.top().x==3); pq.pop();
    REQUIRE(pq.empty()==true);
  }

  SUBCASE("Testing Insertion Ordering"){
    pq.emplace(0,0,0);
    pq.emplace(1,0,0);
    pq.emplace(2,0,0);
    pq.emplace(3,0,0);
    REQUIRE(pq.top().x==0); pq.pop();
    REQUIRE(pq.top().x==1); pq.pop();
    REQUIRE(pq.top().x==2); pq.pop();
    REQUIRE(pq.top().x==3); pq.pop();
    REQUIRE(pq.empty()==true);
  }

  SUBCASE("Testing Mixed Ordering"){
    pq.emplace(0,0,0);
    pq.emplace(1,0,1);
    pq.emplace(2,0,1);
    pq.emplace(3,0,2);
    REQUIRE(pq.top().x==0); pq.pop();
    REQUIRE(pq.top().x==1); pq.pop();
    REQUIRE(pq.top().x==2); pq.pop();
    REQUIRE(pq.top().x==3); pq.pop();
    REQUIRE(pq.empty()==true);
  }
}

TEST_CASE("Checking GridCellZk_pq") {
  GridCellZk_high_pq<int> pq;

  SUBCASE("Testing Elevation Ordering"){
    pq.emplace(0,0,0);
    pq.emplace(1,0,1);
    pq.emplace(2,0,2);
    pq.emplace(3,0,3);
    REQUIRE(pq.top().x==0); pq.pop();
    REQUIRE(pq.top().x==1); pq.pop();
    REQUIRE(pq.top().x==2); pq.pop();
    REQUIRE(pq.top().x==3); pq.pop();
    REQUIRE(pq.empty()==true);
  }

  SUBCASE("Testing Insertion Ordering"){
    pq.emplace(0,0,0);
    pq.emplace(1,0,0);
    pq.emplace(2,0,0);
    pq.emplace(3,0,0);
    REQUIRE(pq.top().x==3); pq.pop();
    REQUIRE(pq.top().x==2); pq.pop();
    REQUIRE(pq.top().x==1); pq.pop();
    REQUIRE(pq.top().x==0); pq.pop();
    REQUIRE(pq.empty()==true);
  }

  SUBCASE("Testing Mixed Ordering"){
    pq.emplace(0,0,0);
    pq.emplace(1,0,1);
    pq.emplace(2,0,1);
    pq.emplace(3,0,2);
    REQUIRE(pq.top().x==0); pq.pop();
    REQUIRE(pq.top().x==2); pq.pop();
    REQUIRE(pq.top().x==1); pq.pop();
    REQUIRE(pq.top().x==3); pq.pop();
    REQUIRE(pq.empty()==true);
  }
}


TEST_CASE("Checking depression filling") {
  RDLOG_DEBUG<<"About to load depressions/testdem1.dem";
  auto elevation_orig = load_grid<int>("depressions/testdem1.dem");
  RDLOG_DEBUG<<"Loaded depressions/testdem1.dem";

  SUBCASE("priority_flood_original"){
    auto elevation = elevation_orig;
    priority_flood_original<Topology::D8>(elevation);
    auto manually_flooded = load_grid<int>("depressions/testdem1.all.out");
    REQUIRE(elevation==manually_flooded);
  }

  SUBCASE("priority_flood_barnes2014"){
    auto elevation = elevation_orig;
    priority_flood_barnes2014<Topology::D8>(elevation);
    auto manually_flooded = load_grid<int>("depressions/testdem1.all.out");
    REQUIRE(elevation==manually_flooded);
  }

  SUBCASE("Zhou2016"){
    auto elevation = elevation_orig;
    priority_flood_zhou2016(elevation);
    auto manually_flooded = load_grid<int>("depressions/testdem1.all.out");
    REQUIRE(elevation==manually_flooded);
  }

  SUBCASE("Wei2018"){
    auto elevation = elevation_orig;
    priority_flood_wei2018(elevation);
    auto manually_flooded = load_grid<int>("depressions/testdem1.all.out");
    REQUIRE(elevation==manually_flooded);
  }

  SUBCASE("fill_depressions_in_place"){
    auto elevation = elevation_orig;
    fill_depressions_in_place<Topology::D8>(elevation);
    auto manually_flooded = load_grid<int>("depressions/testdem1.all.out");
    REQUIRE(elevation==manually_flooded);
  }

  SUBCASE("priority_flood_barnes2014_max_dep"){
    auto elevation = elevation_orig;
    priority_flood_barnes2014_max_dep<Topology::D8>(elevation,1);
    auto manually_flooded = load_grid<int>("depressions/testdem1.1.out");
    REQUIRE(elevation==manually_flooded);
  }

  SUBCASE("priority_flood_barnes2014_max_dep"){
    auto elevation = elevation_orig;
    priority_flood_barnes2014_max_dep<Topology::D8>(elevation,2);
    auto manually_flooded = load_grid<int>("depressions/testdem1.2.out");
    REQUIRE(elevation==manually_flooded);
  }

}



TEST_CASE("Checking depression breaching") {
  RDLOG_DEBUG<<"About to load depressions/testdem1.dem";
  auto elevation_orig = load_grid<int>("breaching/testdem1.dem");
  RDLOG_DEBUG<<"Loaded breaching/testdem1.dem";

  SUBCASE("Lindsay2016 Complete Breaching"){
    auto elevation = elevation_orig;
    complete_breaching_lindsay2016<Topology::D8>(elevation);
    auto manually_flooded = load_grid<int>("breaching/testdem1.complete.out");
    REQUIRE(elevation==manually_flooded);
  }

  SUBCASE("Lindsay2016 Selective Breaching (Length=2, Depth=9e99)"){
    auto elevation = elevation_orig;
    selective_breaching_lindsay2016<Topology::D8>(elevation,2,9999);
    auto manually_flooded = load_grid<int>("breaching/testdem1.selective-len2-depth9999.out");
    REQUIRE(elevation==manually_flooded);
  }

  SUBCASE("Lindsay2016 Selective Breaching (Length=4, Depth=9e99)"){
    auto elevation = elevation_orig;
    selective_breaching_lindsay2016<Topology::D8>(elevation,4,9999);
    auto manually_flooded = load_grid<int>("breaching/testdem1.selective-len4-depth9999.out");
    REQUIRE(elevation==manually_flooded);
  }

  SUBCASE("Lindsay2016 Selective Breaching (Length=4, Depth=2)"){
    auto elevation = elevation_orig;
    selective_breaching_lindsay2016<Topology::D8>(elevation,4,2);
    auto manually_flooded = load_grid<int>("breaching/testdem1.selective-len4-depth2.out");
    REQUIRE(elevation==manually_flooded);
  }

  SUBCASE("Lindsay2016 Selective Breaching (Length=4, Depth=2, Fill Depressions)"){
    auto elevation = elevation_orig;
    selective_breaching_lindsay2016<Topology::D8>(elevation,4,2);
    fill_depressions_in_place<Topology::D8>(elevation);
    auto manually_flooded = load_grid<int>("breaching/testdem1.selective-len4-depth2-filldep.out");
    REQUIRE(elevation==manually_flooded);
  }

  SUBCASE("Lindsay2016 Selective Breaching (Length=4, Depth=8)"){
    auto elevation = elevation_orig;
    selective_breaching_lindsay2016<Topology::D8>(elevation,4,8);
    auto manually_flooded = load_grid<int>("breaching/testdem1.selective-len4-depth8.out");
    REQUIRE(elevation==manually_flooded);
  }

  SUBCASE("Lindsay2016 Constrained Breaching (Length=4, Depth=3)"){
    auto elevation = elevation_orig;
    constrained_breaching_lindsay2016<Topology::D8>(elevation,4,3);
    auto manually_breached = load_grid<int>("breaching/testdem1.constrained-len4-depth3.out");
    REQUIRE(elevation==manually_breached);
  }
}

TEST_CASE("Checking flow accumulation") {
  // Smoke test: ensure that each of the flow metrics runs to completion on a
  // moderately-sized, depression-filled DEM
  const auto terrain = generate_perlin_terrain(300, 123);
  const auto width   = terrain.width();
  const auto height  = terrain.height();
  std::vector<float> dem(terrain.size());
  for(auto i=terrain.i0();i<terrain.size();i++)
    dem[i] = static_cast<float>(terrain(i));
  const GridView<const float> elevations(dem.data(), width, height);
  fill_depressions<float>(elevations, {dem.data(), width, height});

  std::vector<float> props(9*dem.size());
  SUBCASE("D∞")       { flow_proportions_dinf    (elevations, props.data());      }
  SUBCASE("Holmgren") { flow_proportions_holmgren(elevations, props.data(), 0.8); }
  SUBCASE("Quinn")    { flow_proportions_quinn   (elevations, props.data());      }
  SUBCASE("Freeman")  { flow_proportions_freeman (elevations, props.data(), 0.8); }
  SUBCASE("Rho8")     { flow_proportions_rho8    (elevations, props.data());      }
  SUBCASE("Rho4")     { flow_proportions_rho4    (elevations, props.data());      }
  SUBCASE("D8")       { flow_proportions_d8      (elevations, props.data());      }
  SUBCASE("D4")       { flow_proportions_d4      (elevations, props.data());      }

  std::vector<double> accum(dem.size());
  flow_accumulation(props.data(), {accum.data(), width, height});
  CHECK(*std::max_element(accum.begin(), accum.end())>1);
}



TEST_CASE("bucket_fill"){
  SUBCASE("Middle"){
    Array2D<int> check_raster = {
      {1, 1, 1, 1, 1, 1, 1},
      {1, 1, 2, 1, 1, 2, 1},
      {1, 1, 2, 1, 2, 1, 1},
      {1, 1, 2, 2, 1, 1, 1},
      {1, 1, 1, 1, 1, 1, 1},
    };

    Array2D<int> set_raster(check_raster.width(), check_raster.height(), 0);

    std::vector<size_t> q;
    q.emplace_back(set_raster.xy_to_i(2,1));

    bucket_fill<Topology::D8>(check_raster, set_raster, 2, 4, q);

    const Array2D<int> good_raster = {
      {0, 0, 0, 0, 0, 0, 0},
      {0, 0, 4, 0, 0, 4, 0},
      {0, 0, 4, 0, 4, 0, 0},
      {0, 0, 4, 4, 0, 0, 0},
      {0, 0, 0, 0, 0, 0, 0},
    };

    CHECK(set_raster==good_raster);
  }

  SUBCASE("Edges"){
    Array2D<int> check_raster = {
      {1, 1, 1, 1, 1, 2, 1},
      {1, 1, 2, 1, 2, 1, 1},
      {1, 1, 2, 1, 1, 2, 1},
      {1, 1, 2, 2, 1, 1, 1},
      {1, 2, 1, 1, 1, 1, 1},
    };

    Array2D<int> set_raster(check_raster.width(), check_raster.height(), 0);

    bucket_fill_from_edges<Topology::D8>(check_raster, set_raster, 2, 4);

    const Array2D<int> good_raster = {
      {0, 0, 0, 0, 0, 4, 0},
      {0, 0, 4, 0, 4, 0, 0},
      {0, 0, 4, 0, 0, 4, 0},
      {0, 0, 4, 4, 0, 0, 0},
      {0, 4, 0, 0, 0, 0, 0},
    };

    CHECK(set_raster==good_raster);
  }
}

TEST_CASE("DirectionsMatchExpectations"){
  SUBCASE("D8"){
    const auto dx_func = get_dx_for_topology<Topology::D8>();
    const auto dx_good = {0, -1, -1,  0,  1, 1, 1, 0, -1};
    CHECK(std::equal(dx_func.begin(), dx_func.end(), dx_good.begin()));

    const auto dy_func = get_dy_for_topology<Topology::D8>();
    const auto dy_good = {0,  0, -1, -1, -1, 0, 1, 1,  1};
    CHECK(std::equal(dy_func.begin(), dy_func.end(), dy_good.begin()));

    CHECK(!std::equal(dx_func.begin(), dx_func.end(), dy_func.begin()));

    CHECK(get_nmax_for_topology<Topology::D8>() == 8);
  }

  SUBCASE("D4"){
    const auto dx_func = get_dx_for_topology<Topology::D4>();
    const auto dx_good =  {0, -1,  0, 1, 0};
    CHECK(std::equal(dx_func.begin(), dx_func.end(), dx_good.begin()));

    const auto dy_func = get_dy_for_topology<Topology::D4>();
    const auto dy_good = {0,  0, -1, 0, 1};
    CHECK(std::equal(dy_func.begin(), dy_func.end(), dy_good.begin()));

    CHECK(!std::equal(dx_func.begin(), dx_func.end(), dy_func.begin()));

    CHECK(get_nmax_for_topology<Topology::D4>() == 4);
  }
}

#ifdef RICHDEM_USE_BOOST_SERIALIZATION
TEST_CASE("Array2D serialization"){
  auto original = generate_perlin_terrain(30, 123456);

  const auto tmpdir = fs::temp_directory_path();
  const auto tmpfile = tmpdir / "serialized_array2d";

  {
    std::ofstream ofs(tmpfile);
    boost::archive::binary_oarchive oa(ofs);
    oa << original;
  }

  Array2D<double> recovered;
  {
    std::ifstream ifs(tmpfile);
    boost::archive::binary_iarchive ia(ifs);
    ia >> recovered;
  }

  CHECK(original == recovered);
}
#endif
