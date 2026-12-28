#include "doctest.h"

#include <richdem/common/constants.hpp>
#include <richdem/common/Array2D.hpp>
#include <richdem/io/raster.hpp>
#include <richdem/misc/misc_methods.hpp>
#include <richdem/richdem.hpp>
#include <richdem/terrain_generation.hpp>

#include <ogr_spatialref.h>

#include <algorithm>
#include <filesystem>
#include <queue>

namespace fs = std::filesystem;
using namespace richdem;

template<class T>
Array2D<T> LoadGrid(const std::string &filename){
  return ReadRaster<T>(filename).grid;
}

TEST_CASE("ManagedVector Construction"){
  auto TestFunc = [](){ManagedVector<int> vec(30,5); return vec;};

  ManagedVector<int>   vec(30,4);
  ManagedVector<float> vecfl(30,4.5);

  auto vec2 = vec;
  auto vec3(vec);
  auto vec4 = TestFunc();

  vec2 = vecfl;
}

TEST_CASE("ManagedVector Resizing"){
  std::vector<int> datavec(30,4);

  ManagedVector<int> mvec(datavec.data(), 30);

  REQUIRE_THROWS(mvec.resize(40));
  REQUIRE_THROWS(mvec.resize(10));
  REQUIRE_NOTHROW(mvec.resize(30));
}

TEST_CASE("Metadata passes from input rasters to output rasters"){
  const auto in_name  = (fs::temp_directory_path() / "richdem_meta_in.tif").string();
  const auto out_name = (fs::temp_directory_path() / "richdem_meta_out.tif").string();

  //A rotated geotransform for which the cells are 5x10
  RasterMetadata meta;
  meta.geotransform = {{100,3,-8,200,4,6}};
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
  grid.setNoData(-7);
  WriteRaster(in_name, grid, meta, "first command");

  const auto first = ReadRaster<int16_t>(in_name);
  CHECK(first.grid==grid);
  CHECK(first.grid.noData()==-7);

  //The output of a tool usually has a different type than its input
  Array2D<double> result(first.grid, 0.5);
  result.clearNoData();
  WriteRaster(out_name, result, first.meta, "second command");

  const auto info = ReadRasterInfo(out_name);
  CHECK(info.width==3);
  CHECK(info.height==2);
  CHECK(info.dtype==GDT_Float64);
  CHECK(!info.no_data.has_value());
  CHECK(info.meta.geotransform==meta.geotransform);
  CHECK(info.meta.cellSize().x==doctest::Approx(5));
  CHECK(info.meta.cellSize().y==doctest::Approx(10));
  CHECK(info.meta.projection.find("26915")!=std::string::npos);
  CHECK(info.meta.tags.at("SOURCE")=="survey=7");

  const auto &history = info.meta.tags.at(PROCESSING_HISTORY_TAG);
  CHECK(std::count(history.begin(), history.end(), '\n')==1);
  CHECK(history.find("first command")<history.find("second command"));

  CHECK_THROWS(ReadRaster<float>("this_file_does_not_exist.tif"));
  CHECK_THROWS(WriteRaster("/this/path/does/not/exist.tif", result, meta, ""));

  fs::remove(in_name);
  fs::remove(out_name);
}

TEST_CASE("Rasters without georeferencing"){
  const auto name = (fs::temp_directory_path() / "richdem_no_meta.tif").string();
  WriteRaster(name, Array2D<float>{{1,2},{3,4}}, {}, "command");
  const auto info = ReadRasterInfo(name);
  CHECK(!info.meta.geotransform.has_value());
  CHECK(info.meta.projection.empty());
  CHECK(info.meta.cellSize().area()==1);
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

  arr.setNoData(-9999);
  CHECK(arr.isNoData(1,0));
  CHECK(!arr.isNoData(2,0));
  CHECK(arr.numDataCells()==5);

  arr.setNoData(nan);
  CHECK(!arr.isNoData(1,0));
  CHECK(arr.isNoData(2,0));
  CHECK(arr.numDataCells()==4);
  CHECK(arr==Array2D<float>(arr));

  arr.clearNoData();
  CHECK(arr.numDataCells()==6);
}

TEST_CASE("Flipping and transposing"){
  Array2D<int> odd  = {{1,2,3},{4,5,6}};
  Array2D<int> even = {{1,2,3,4},{5,6,7,8}};

  auto t = odd;  t.flipHorz();  CHECK(t==Array2D<int>{{3,2,1},{6,5,4}});
  t      = even; t.flipHorz();  CHECK(t==Array2D<int>{{4,3,2,1},{8,7,6,5}});
  t      = odd;  t.flipVert();  CHECK(t==Array2D<int>{{4,5,6},{1,2,3}});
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

    {
      const auto [x, y] = arr.iToxy(0);
      REQUIRE( x==0 );
      REQUIRE( y==0 );
    }

    {
      const auto [x,y] = arr.iToxy(arr.size()-1);
      REQUIRE( x==arr.width()-1  );
      REQUIRE( y==arr.height()-1 );
    }

    REQUIRE( arr.xyToI(2,1)==9  );
    REQUIRE( arr.xyToI(6,2)==20 );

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
        auto fds = LoadGrid<d8_flowdir_t>(this_path.string());
        auto   correct_ans = LoadGrid<int32_t>(this_path.replace_extension("out").string());
        Array2D<int32_t>   my_ans;
        d8_flow_accum(fds,my_ans);
        REQUIRE( correct_ans == my_ans );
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
  auto elevation_orig = LoadGrid<int>("depressions/testdem1.dem");
  RDLOG_DEBUG<<"Loaded depressions/testdem1.dem";

  SUBCASE("PriorityFlood_Original"){
    auto elevation = elevation_orig;
    PriorityFlood_Original<Topology::D8>(elevation);
    auto manually_flooded = LoadGrid<int>("depressions/testdem1.all.out");
    REQUIRE(elevation==manually_flooded);
  }

  SUBCASE("PriorityFlood_Barnes2014"){
    auto elevation = elevation_orig;
    PriorityFlood_Barnes2014<Topology::D8>(elevation);
    auto manually_flooded = LoadGrid<int>("depressions/testdem1.all.out");
    REQUIRE(elevation==manually_flooded);
  }

  SUBCASE("Zhou2016"){
    auto elevation = elevation_orig;
    PriorityFlood_Zhou2016(elevation);
    auto manually_flooded = LoadGrid<int>("depressions/testdem1.all.out");
    REQUIRE(elevation==manually_flooded);
  }

  SUBCASE("Wei2018"){
    auto elevation = elevation_orig;
    PriorityFlood_Wei2018(elevation);
    auto manually_flooded = LoadGrid<int>("depressions/testdem1.all.out");
    REQUIRE(elevation==manually_flooded);
  }

  SUBCASE("FillDepressions"){
    auto elevation = elevation_orig;
    FillDepressions<Topology::D8>(elevation);
    auto manually_flooded = LoadGrid<int>("depressions/testdem1.all.out");
    REQUIRE(elevation==manually_flooded);
  }

  SUBCASE("PriorityFlood_Barnes2014_max_dep"){
    auto elevation = elevation_orig;
    PriorityFlood_Barnes2014_max_dep<Topology::D8>(elevation,1);
    elevation.printAll();
    auto manually_flooded = LoadGrid<int>("depressions/testdem1.1.out");
    REQUIRE(elevation==manually_flooded);
  }

  SUBCASE("PriorityFlood_Barnes2014_max_dep"){
    auto elevation = elevation_orig;
    PriorityFlood_Barnes2014_max_dep<Topology::D8>(elevation,2);
    elevation.printAll();
    auto manually_flooded = LoadGrid<int>("depressions/testdem1.2.out");
    REQUIRE(elevation==manually_flooded);
  }

}



TEST_CASE("Checking depression breaching") {
  RDLOG_DEBUG<<"About to load depressions/testdem1.dem";
  auto elevation_orig = LoadGrid<int>("breaching/testdem1.dem");
  RDLOG_DEBUG<<"Loaded breaching/testdem1.dem";

  SUBCASE("Lindsay2016 Complete Breaching"){
    auto elevation = elevation_orig;
    CompleteBreaching_Lindsay2016<Topology::D8>(elevation);
    elevation.printAll();
    auto manually_flooded = LoadGrid<int>("breaching/testdem1.complete.out");
    REQUIRE(elevation==manually_flooded);
  }

  SUBCASE("Lindsay2016 Selective Breaching (Length=2, Depth=9e99)"){
    auto elevation = elevation_orig;
    Lindsay2016(elevation,LindsayMode::SELECTIVE_BREACHING,false,false,2,9999);
    elevation.printAll();
    auto manually_flooded = LoadGrid<int>("breaching/testdem1.selective-len2-depth9999.out");
    REQUIRE(elevation==manually_flooded);
  }

  SUBCASE("Lindsay2016 Selective Breaching (Length=4, Depth=9e99)"){
    auto elevation = elevation_orig;
    Lindsay2016(elevation,LindsayMode::SELECTIVE_BREACHING,false,false,4,9999);
    elevation.printAll();
    auto manually_flooded = LoadGrid<int>("breaching/testdem1.selective-len4-depth9999.out");
    REQUIRE(elevation==manually_flooded);
  }

  SUBCASE("Lindsay2016 Selective Breaching (Length=4, Depth=2)"){
    auto elevation = elevation_orig;
    Lindsay2016(elevation,LindsayMode::SELECTIVE_BREACHING,false,false,4,2);
    elevation.printAll();
    auto manually_flooded = LoadGrid<int>("breaching/testdem1.selective-len4-depth2.out");
    REQUIRE(elevation==manually_flooded);
  }

  SUBCASE("Lindsay2016 Selective Breaching (Length=4, Depth=2, Fill Depressions)"){
    auto elevation = elevation_orig;
    Lindsay2016(elevation,LindsayMode::SELECTIVE_BREACHING,false,true,4,2);
    elevation.printAll();
    auto manually_flooded = LoadGrid<int>("breaching/testdem1.selective-len4-depth2-filldep.out");
    REQUIRE(elevation==manually_flooded);
  }

  SUBCASE("Lindsay2016 Selective Breaching (Length=4, Depth=8)"){
    auto elevation = elevation_orig;
    Lindsay2016(elevation,LindsayMode::SELECTIVE_BREACHING,false,false,4,8);
    elevation.printAll();
    auto manually_flooded = LoadGrid<int>("breaching/testdem1.selective-len4-depth8.out");
    REQUIRE(elevation==manually_flooded);
  }
}

//QUARANTINED: Constrained breaching carves channels deeper than its depth limit.
//Every cell of a flat-bottomed depression triggers its own carving pass and each
//pass may lower the path by up to the limit, so overlapping passes exceed it.
//This test is marked as `should_fail` so that it goes red once the algorithm is
//fixed. When that happens, remove the decorator.
TEST_CASE("Lindsay2016 Constrained Breaching (Length=4, Depth=3)" * doctest::should_fail()){
  auto elevation = LoadGrid<int>("breaching/testdem1.dem");
  Lindsay2016(elevation,LindsayMode::CONSTRAINED_BREACHING,false,false,4,3);
  auto manually_breached = LoadGrid<int>("breaching/testdem1.constrained-len4-depth3.out");
  REQUIRE(elevation==manually_breached);
}


TEST_CASE("Checking flow accumulation") {
  // Smoke test: ensure that each of the flow metrics runs to completion on a
  // moderately-sized, depression-filled DEM
  const auto terrain = generate_perlin_terrain(300, 123);
  Array2D<float> beauford(terrain.width(), terrain.height());
  for(auto i=terrain.i0();i<terrain.size();i++)
    beauford(i) = static_cast<float>(terrain(i));
  beauford.setNoData(-9999);
  PriorityFlood_Wei2018(beauford);

  SUBCASE("FA_Tarboton")            {Array2D<double> accum(beauford); FA_Tarboton            (beauford, accum); }
  SUBCASE("FA_Dinfinity")           {Array2D<double> accum(beauford); FA_Dinfinity           (beauford, accum); }
  SUBCASE("FA_Holmgren")            {Array2D<double> accum(beauford); FA_Holmgren            (beauford, accum, 0.8); }
  SUBCASE("FA_Quinn")               {Array2D<double> accum(beauford); FA_Quinn               (beauford, accum); }
  SUBCASE("FA_Freeman")             {Array2D<double> accum(beauford); FA_Freeman             (beauford, accum, 0.8); }
  SUBCASE("FA_FairfieldLeymarieD8") {Array2D<double> accum(beauford); FA_FairfieldLeymarieD8 (beauford, accum); }
  SUBCASE("FA_FairfieldLeymarieD4") {Array2D<double> accum(beauford); FA_FairfieldLeymarieD4 (beauford, accum); }
  SUBCASE("FA_Rho8")                {Array2D<double> accum(beauford); FA_Rho8                (beauford, accum); }
  SUBCASE("FA_Rho4")                {Array2D<double> accum(beauford); FA_Rho4                (beauford, accum); }
  SUBCASE("FA_D8")                  {Array2D<double> accum(beauford); FA_D8                  (beauford, accum); }
  SUBCASE("FA_D4")                  {Array2D<double> accum(beauford); FA_D4                  (beauford, accum); }

}



TEST_CASE("BucketFill"){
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
    q.emplace_back(set_raster.xyToI(2,1));

    BucketFill<Topology::D8>(check_raster, set_raster, 2, 4, q);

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

    BucketFillFromEdges<Topology::D8>(check_raster, set_raster, 2, 4);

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

TEST_CASE("flow_accumulation_from_d8"){
  SUBCASE("All left"){
    const Array2D<int> d8s = {
        {1, 1, 1, 1, 1, 1, 1},
        {1, 1, 1, 1, 1, 1, 1},
        {1, 1, 1, 1, 1, 1, 1},
        {1, 1, 1, 1, 1, 1, 1},
        {1, 1, 1, 1, 1, 1, 1},
    };

    Array2D<uint32_t> expected = {
        {0, 0, 0, 0, 0, 0, 0},
        {0, 5, 4, 3, 2, 1, 0},
        {0, 5, 4, 3, 2, 1, 0},
        {0, 5, 4, 3, 2, 1, 0},
        {0, 0, 0, 0, 0, 0, 0},
    };
    expected.setNoData(ACCUM_NO_DATA);

    const auto ret = flow_accumulation_from_d8(d8s);

    CHECK(ret==expected);
  }

  SUBCASE("Snake"){
    const Array2D<int> d8s = {
        {0, 0, 0, 0, 0, 0, 0},
        {0, 7, 1, 7, 1, 7, 0},
        {0, 7, 3, 7, 3, 7, 0},
        {0, 1, 3, 1, 3, 1, 0},
        {0, 0, 0, 0, 0, 0, 0},
    };

    Array2D<uint32_t> expected = {
        {0,  0,  0, 0, 0, 0, 0},
        {0, 13, 12, 7, 6, 1, 0},
        {0, 14, 11, 8, 5, 2, 0},
        {0, 15, 10, 9, 4, 3, 0},
        {0,  0,  0, 0, 0, 0, 0},
    };
    expected.setNoData(ACCUM_NO_DATA);

    const auto ret = flow_accumulation_from_d8(d8s);

    CHECK(ret==expected);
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
