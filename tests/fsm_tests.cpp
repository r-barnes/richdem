#include "doctest.h"

#include <richdem/depressions/fill_spill_merge.hpp>
#include <richdem/terrain_generation.hpp>

#include <filesystem>
#include <random>
#include <sstream>

using namespace richdem;
using namespace richdem::dephier;

#ifdef CODE_COVERAGE
  #pragma message "FSM is using a small number of test cases for code coverage estimation. Disable code coverage to enable more extensive tests."
  const int number_of_small_tests = 50;
  const int number_of_large_tests = 5;
#else
  #pragma message "FSM is using a large number of test cases to judge correctness. Enabling code coverage will reduce the number of test cases used."
  const int number_of_small_tests = 6000;
  const int number_of_large_tests = 500;
#endif

template<class T>
double max_array_diff(const Array2D<T> &a, const Array2D<T> &b){
  double max_diff = 0;
  for(auto i=a.i0();i<a.size();i++){
    max_diff = std::max(max_diff, (double)std::abs(a(i)-b(i)));
  }
  return max_diff;
}

template<class T>
bool array_values_equal(const Array2D<T> &a, const Array2D<T> &b){
  for(auto i=a.i0();i<a.size();i++){
    if(a(i)!=b(i)){
      return false;
    }
  }
  return true;
}

template<class T>
bool array_values_all_equal(const Array2D<T> &a, const T val){
  for(auto i=a.i0();i<a.size();i++){
    if(a(i)!=val){
      return false;
    }
  }
  return true;
}

template<class T>
bool equal_or_both_nan(const T a, const T b){
  return (a == b || (std::isnan(a) && std::isnan(b)));
}



std::mt19937_64 gen;

Array2D<double> random_terrain(std::mt19937_64 &gen, const int min_size, const int max_size){
  static std::uniform_int_distribution<uint32_t> seed_dist;

  std::uniform_int_distribution<int> size_dist(min_size, max_size);

  return generate_perlin_terrain(size_dist(gen), seed_dist(gen));
}

Array2D<double> random_integer_terrain(std::mt19937_64 &gen, const int min_size, const int max_size){
  static std::uniform_int_distribution<uint32_t> seed_dist;

  std::uniform_int_distribution<int> size_dist(min_size, max_size);

  const auto size = size_dist(gen);
  Array2D<double> dem(size, size);
  generate_perlin_terrain(dem, seed_dist(gen));
  for(auto i=dem.i0();i<dem.size();i++){
    dem(i) *= 100;
    dem(i) = static_cast<int>(dem(i));
  }

  return dem;
}


TEST_CASE("Depression volume"){
  CHECK_EQ(depression_volume(2, 5, 10), 0);
  CHECK_EQ(depression_volume(3, 5, 10), 5);
  CHECK_EQ(depression_volume(4, 5, 10), 10);
}

TEST_CASE("Determine water level"){
  SUBCASE("Depression volume exactly equals water volume"){
    double sill_wtd = -2;
    const auto water_level = determine_water_level(sill_wtd, 10, 4, 5, 10);
    CHECK_EQ(sill_wtd, -2);
    CHECK_EQ(water_level, 4); //Water elevation equals the sill elevation
  }

  SUBCASE("Water volume is less than the depression volume"){
    double sill_wtd = -2;
    const auto water_level = determine_water_level(sill_wtd, 8, 4, 5, 10);
    CHECK_EQ(sill_wtd, -2);
    CHECK_EQ(water_level, 18/5.0); //Water elevation equals the sill elevation
  }

  SUBCASE("Water volume is greater than the depression volume"){
    double sill_wtd = -2;
    const auto water_level = determine_water_level(sill_wtd, 12, 4, 5, 10);
    CHECK_EQ(sill_wtd, 0);
    //Water elevation equals the sill elevation since the sill absorbs all
    //excess
    CHECK_EQ(water_level, 4);
  }
}



TEST_CASE("move_water_into_pits 1"){
  const Array2D<double> topo = {
      {-9, -9, -9, -9, -9, -9, -9, -9, -9, -9},
      {-9,  9,  9,  9,  9,  9,  9,  9,  9, -9},
      {-9,  9,  8,  8,  8,  8,  7,  6,  9, -9},
      {-9,  9,  8,  7,  8,  7,  6,  5,  9, -9},
      {-9,  9,  8,  7,  8,  6,  5,  4,  9, -9},
      {-9,  9,  8,  8,  8,  5,  4,  3,  9, -9},
      {-9,  9,  7,  6,  5,  4,  3,  2,  9, -9},
      {-9,  9,  7,  6,  5,  4,  3,  1,  9, -9},
      {-9,  9,  9,  9,  9,  9,  9,  9,  9, -9},
      {-9, -9, -9, -9, -9, -9, -9, -9, -9, -9},
  };

  Array2D<dh_label_t> label(topo.width(), topo.height(), NO_DEP);
  label.set_edges(OCEAN);

  Array2D<flowdir_t> flowdirs(topo.width(), topo.height(), NO_FLOW);
  Array2D<double> wtd(topo.width(), topo.height(), 0);

  auto DH = get_depression_hierarchy<double,Topology::D8>(topo, label, flowdirs);

  const Array2D<dh_label_t> label_good = {
    {0,0,0,0,0,0,0,0,0,0},
    {0,0,0,0,0,0,0,0,0,0},
    {0,0,2,2,1,1,1,1,0,0},
    {0,0,2,2,1,1,1,1,0,0},
    {0,0,2,2,1,1,1,1,0,0},
    {0,0,1,1,1,1,1,1,0,0},
    {0,0,1,1,1,1,1,1,0,0},
    {0,0,1,1,1,1,1,1,0,0},
    {0,0,0,0,0,0,0,0,0,0},
    {0,0,0,0,0,0,0,0,0,0}
  };

  const Array2D<flowdir_t> flowdirs_good = {
    {0,0,0,0,0,0,0,0,0,0},
    {0,8,4,4,4,4,4,4,6,0},
    {0,8,6,7,6,6,6,7,6,0},
    {0,8,6,7,6,6,6,7,6,0},
    {0,8,5,0,6,6,6,7,6,0},
    {0,8,6,6,6,6,6,7,6,0},
    {0,8,6,5,6,5,6,7,6,0},
    {0,8,5,4,5,4,5,0,6,0},
    {0,6,6,6,6,6,6,6,6,0},
    {0,0,0,0,0,0,0,0,0,0}
  };

  CHECK(array_values_equal(label,label_good));
  CHECK(array_values_equal(flowdirs,flowdirs_good));

  wtd.set_all(1);

  move_water_into_pits<double, double>(topo, label, flowdirs, DH, wtd);

  CHECK(array_values_all_equal(wtd,0.0));

  CHECK_EQ(DH.at(0).water_vol, 64);
  CHECK_EQ(DH.at(1).water_vol, 30);
  CHECK_EQ(DH.at(2).water_vol,  6);

  CHECK_EQ(DH.at(0).parent, NO_VALUE);
  CHECK_EQ(DH.at(1).parent, 3);
  CHECK_EQ(DH.at(2).parent, 3);
  CHECK_EQ(DH.at(3).parent, 0);

  CHECK(std::isnan(DH.at(0).dep_vol));
  CHECK_EQ(DH.at(1).dep_vol,  73);
  CHECK_EQ(DH.at(2).dep_vol,   2);
  CHECK_EQ(DH.at(3).dep_vol, 111);
}
//TODO: Add second test case with more tests and clearer outlets


void move_water_into_pits_repeatedly(const int count, const int min_size, const int max_size){
  #pragma omp parallel for
  for(int i=0;i<count;i++){
    std::stringstream oss;

    Array2D<double> dem;

    #pragma omp critical
    {
      oss<<gen;
      dem = random_integer_terrain(gen, min_size, max_size);
      std::cerr<<"move_water_into_pits Repeatedly #"<<i<<std::endl;
    }

    Array2D<dh_label_t> labels  (dem.width(), dem.height(), NO_DEP );
    Array2D<flowdir_t>  flowdirs(dem.width(), dem.height(), NO_FLOW);

    dem.set_edges(-1);
    labels.set_edges(OCEAN);

    const auto labels_orig = labels;

    auto deps1 = get_depression_hierarchy<double,Topology::D8>(dem, labels, flowdirs);

    Array2D<double> wtd(dem.width(), dem.height(), 1);

    move_water_into_pits<double,double>(dem, labels, flowdirs, deps1, wtd);

    labels = labels_orig;
    auto deps2 = get_depression_hierarchy<double,Topology::D8>(dem, labels, flowdirs);

    wtd.set_all(0);

    for(const auto &dep: deps1){
      if(dep.water_vol>0 && dep.pit_cell!=NO_VALUE){
        wtd(dep.pit_cell) = dep.water_vol;
      }
    }

    move_water_into_pits<double,double>(dem, labels, flowdirs, deps2, wtd);

    CHECK_EQ(deps1.size(), deps2.size());
    for(size_t i=1;i<deps1.size();i++){
      CHECK_EQ(deps1.at(i).water_vol, deps2.at(i).water_vol);
    }
  }
}

TEST_CASE("move_water_into_pits Repeatedly"){
  move_water_into_pits_repeatedly(number_of_small_tests,  10,  30);
  move_water_into_pits_repeatedly(number_of_large_tests, 100, 300);
}



TEST_CASE("Backfill Depression"){
  const Array2D<double> topo = {
      {-9, -9, -9, -9, -9, -9, -9, -9, -9, -9},
      {-9,  6,  6,  6,  6,  6,  6,  6,  6, -9},
      {-9,  6,  1,  6,  1,  1,  6,  1,  6, -9},
      {-9,  6,  1,  6,  1,  3,  6,  1,  6, -9},
      {-9,  6,  1,  6,  2,  1,  4,  1,  6, -9},
      {-9,  6,  1,  6,  1,  1,  6,  1,  6, -9},
      {-9,  6,  1,  6,  6,  6,  6,  1,  6, -9},
      {-9,  6,  1,  1,  1,  1,  1,  1,  6, -9},
      {-9,  6,  6,  6,  6,  6,  6,  6,  6, -9},
      {-9, -9, -9, -9, -9, -9, -9, -9, -9, -9},
  };

  Array2D<double> wtd(topo.width(), topo.height());

  std::vector<flat_c_idx> cells_affected = {
    topo.xy_to_i(4,2), topo.xy_to_i(5,2),
    topo.xy_to_i(4,3), topo.xy_to_i(5,3),
    topo.xy_to_i(4,4), topo.xy_to_i(5,4),
    topo.xy_to_i(4,5), topo.xy_to_i(5,5),
  };

  backfill_depression(4.0, topo, wtd, cells_affected);

  const Array2D<double> wtd_good = {
      { 0,  0,  0,  0,  0,  0,  0,  0,  0,  0},
      { 0,  0,  0,  0,  0,  0,  0,  0,  0,  0},
      { 0,  0,  0,  0,  3,  3,  0,  0,  0,  0},
      { 0,  0,  0,  0,  3,  1,  0,  0,  0,  0},
      { 0,  0,  0,  0,  2,  3,  0,  0,  0,  0},
      { 0,  0,  0,  0,  3,  3,  0,  0,  0,  0},
      { 0,  0,  0,  0,  0,  0,  0,  0,  0,  0},
      { 0,  0,  0,  0,  0,  0,  0,  0,  0,  0},
      { 0,  0,  0,  0,  0,  0,  0,  0,  0,  0},
      { 0,  0,  0,  0,  0,  0,  0,  0,  0,  0},
  };

  CHECK(array_values_equal(wtd,wtd_good));
}



TEST_CASE("fill_depressions_with_water"){
  const Array2D<double> topo = {
      {-9, -9, -9, -9, -9, -9, -9, -9, -9, -9},
      {-9,  6,  6,  6,  6,  6,  6,  6,  6, -9},
      {-9,  6,  1,  6,  1,  1,  6,  1,  6, -9},
      {-9,  6,  1,  6,  3,  3,  6,  1,  6, -9},
      {-9,  6,  1,  6,  2,  1,  4,  1,  6, -9},
      {-9,  6,  1,  6,  1,  1,  6,  1,  6, -9},
      {-9,  6,  1,  6,  6,  6,  6,  1,  6, -9},
      {-9,  6,  1,  1,  1,  1,  1,  1,  6, -9},
      {-9,  6,  6,  6,  6,  6,  6,  6,  6, -9},
      {-9, -9, -9, -9, -9, -9, -9, -9, -9, -9},
  };

  const Array2D<dh_label_t> label = {
      { 0,  0,  0,  0,  0,  0,  0,  0,  0,  0},
      { 0,  1,  1,  2,  2,  2,  2,  1,  1,  0},
      { 0,  1,  1,  2,  2,  2,  2,  1,  1,  0},
      { 0,  1,  1,  2,  2,  2,  2,  1,  1,  0},
      { 0,  1,  1,  2,  2,  2,  2,  1,  1,  0},
      { 0,  1,  1,  2,  2,  2,  2,  1,  1,  0},
      { 0,  1,  1,  2,  2,  2,  2,  1,  1,  0},
      { 0,  1,  1,  1,  1,  1,  1,  1,  1,  0},
      { 0,  1,  1,  1,  1,  1,  1,  1,  1,  0},
      { 0,  0,  0,  0,  0,  0,  0,  0,  0,  0},
  };

  Array2D<double> wtd(topo.width(), topo.height(), 0.0);

  const auto pit_cell = topo.xy_to_i(4,2);
  const auto out_cell = topo.xy_to_i(4,3);

  REQUIRE(topo(pit_cell)==1);

  const std::unordered_set<dh_label_t> dep_labels = {2};

  SUBCASE("No water to add"){
    wtd(4,3) = -0.5;
    const auto wtd_good = wtd;
    const double water_vol = 0;
    fill_depressions_with_water(pit_cell, out_cell, dep_labels, water_vol, topo, label, wtd);
    CHECK_EQ(wtd, wtd_good);
  }

  SUBCASE("Standard Case"){
    wtd.set_all(0);
    const double water_vol = 3.0;
    fill_depressions_with_water(pit_cell, out_cell, dep_labels, water_vol, topo, label, wtd);

    const auto W = 1.5;
    const Array2D<double> wtd_good = {
        { 0,  0,  0,  0,  0,  0,  0,  0,  0,  0},
        { 0,  0,  0,  0,  0,  0,  0,  0,  0,  0},
        { 0,  0,  0,  0,  W,  W,  0,  0,  0,  0},
        { 0,  0,  0,  0,  0,  0,  0,  0,  0,  0},
        { 0,  0,  0,  0,  0,  0,  0,  0,  0,  0},
        { 0,  0,  0,  0,  0,  0,  0,  0,  0,  0},
        { 0,  0,  0,  0,  0,  0,  0,  0,  0,  0},
        { 0,  0,  0,  0,  0,  0,  0,  0,  0,  0},
        { 0,  0,  0,  0,  0,  0,  0,  0,  0,  0},
        { 0,  0,  0,  0,  0,  0,  0,  0,  0,  0},
    };

    CHECK(max_array_diff(wtd,wtd_good)<1e-6);
  }

  SUBCASE("Sill Cell Aborbs some water"){
    wtd(4,3) = -1;
    const double water_vol = 5.0;
    fill_depressions_with_water(pit_cell, out_cell, dep_labels, water_vol, topo, label, wtd);

    const auto W = 2.0;
    const Array2D<double> wtd_good = {
        { 0,  0,  0,  0,  0,  0,  0,  0,  0,  0},
        { 0,  0,  0,  0,  0,  0,  0,  0,  0,  0},
        { 0,  0,  0,  0,  W,  W,  0,  0,  0,  0},
        { 0,  0,  0,  0,  0,  0,  0,  0,  0,  0},
        { 0,  0,  0,  0,  0,  0,  0,  0,  0,  0},
        { 0,  0,  0,  0,  0,  0,  0,  0,  0,  0},
        { 0,  0,  0,  0,  0,  0,  0,  0,  0,  0},
        { 0,  0,  0,  0,  0,  0,  0,  0,  0,  0},
        { 0,  0,  0,  0,  0,  0,  0,  0,  0,  0},
        { 0,  0,  0,  0,  0,  0,  0,  0,  0,  0},
    };

    CHECK(max_array_diff(wtd,wtd_good)<1e-6);
  }

  SUBCASE("Passes over a saddle"){
    const double water_vol = 19.0;
    const auto out_cell = topo.xy_to_i(6,4);
    fill_depressions_with_water(pit_cell, out_cell, dep_labels, water_vol, topo, label, wtd);

    const Array2D<double> wtd_good = {
        { 0,  0,  0,  0,  0,  0,  0,  0,  0,  0},
        { 0,  0,  0,  0,  0,  0,  0,  0,  0,  0},
        { 0,  0,  0,  0,  3,  3,  0,  0,  0,  0},
        { 0,  0,  0,  0,  1,  1,  0,  0,  0,  0},
        { 0,  0,  0,  0,  2,  3,  0,  0,  0,  0},
        { 0,  0,  0,  0,  3,  3,  0,  0,  0,  0},
        { 0,  0,  0,  0,  0,  0,  0,  0,  0,  0},
        { 0,  0,  0,  0,  0,  0,  0,  0,  0,  0},
        { 0,  0,  0,  0,  0,  0,  0,  0,  0,  0},
        { 0,  0,  0,  0,  0,  0,  0,  0,  0,  0},
    };

    CHECK(max_array_diff(wtd,wtd_good)<1e-6);
  }

  SUBCASE("Passes over a saddle and sill absorbs some"){
    const double water_vol = 19.5;
    const auto out_cell = topo.xy_to_i(6,4);
    wtd(6,4) = -1;
    fill_depressions_with_water(pit_cell, out_cell, dep_labels, water_vol, topo, label, wtd);

    const Array2D<double> wtd_good = {
        { 0,  0,  0,  0,  0,  0,  0,  0,  0,  0},
        { 0,  0,  0,  0,  0,  0,  0,  0,  0,  0},
        { 0,  0,  0,  0,  3,  3,  0,  0,  0,  0},
        { 0,  0,  0,  0,  1,  1,  0,  0,  0,  0},
        { 0,  0,  0,  0,  2,  3,-.5,  0,  0,  0},
        { 0,  0,  0,  0,  3,  3,  0,  0,  0,  0},
        { 0,  0,  0,  0,  0,  0,  0,  0,  0,  0},
        { 0,  0,  0,  0,  0,  0,  0,  0,  0,  0},
        { 0,  0,  0,  0,  0,  0,  0,  0,  0,  0},
        { 0,  0,  0,  0,  0,  0,  0,  0,  0,  0},
    };

    CHECK(max_array_diff(wtd,wtd_good)<1e-6);
  }
}



void randomized_heavy_flooding_vs_priority_flood(const int count, const int min_size, const int max_size){
  #pragma omp parallel for
  for(int i=0;i<count;i++){
    std::stringstream oss;

    Array2D<double> dem;

    #pragma omp critical
    {
      oss<<gen;
      dem = random_terrain(gen, min_size, max_size);
      std::cerr<<"Randomized Heavy Flooding vs Priority-Flood #"<<i<<std::endl;
    }

    Array2D<dh_label_t> labels  (dem.width(), dem.height(), NO_DEP );
    Array2D<flowdir_t>  flowdirs(dem.width(), dem.height(), NO_FLOW);

    dem.set_edges(-1);
    labels.set_edges(OCEAN);

    auto deps = get_depression_hierarchy<double,Topology::D8>(dem, labels, flowdirs);

    //wtd with a *lot* of initial surface water
    Array2D<double> wtd(dem.width(), dem.height(), 100);

    try {
      fill_spill_merge(dem, labels, flowdirs, deps, wtd);
    } catch (const std::exception &e) {
      std::cerr<<"fill_spill_merge failed because of \""<<e.what()<<"\" with width = "<<dem.width()<<" height = "<<dem.height()<<" state = "<<oss.str()<<std::endl;
      throw e;
    }

    for(auto i=dem.i0(); i<dem.size(); i++){
      if(!dem.is_no_data(i)){
        dem(i) += wtd(i);
      }
    }

    auto comparison_dem = dem;
    priority_flood_zhou2016(comparison_dem);

    CHECK_MESSAGE(
      max_array_diff(comparison_dem,dem)<1e-6,
      "Randomized Heavy Flooding vs Priority-Flood failed with width = ", dem.width(), " height = ", dem.height(), " state = ", oss.str()
    );
  }
}

TEST_CASE("Randomized Heavy Flooding vs Priority-Flood"){
  randomized_heavy_flooding_vs_priority_flood(number_of_small_tests,  10,  30);
  randomized_heavy_flooding_vs_priority_flood(number_of_large_tests, 100, 300);
}



void randomized_testing_of_repeated_fsm(const int count, const int min_size, const int max_size){
  #pragma omp parallel for
  for(int i=0;i<count;i++){
    std::stringstream oss;

    Array2D<double> dem;
    #pragma omp critical
    {
      oss<<gen;
      dem = random_integer_terrain(gen, min_size, max_size);
      std::cerr<<"Randomized Testing of Repeated FSM #"<<i<<std::endl;
    }

    Array2D<dh_label_t> label   (dem.width(), dem.height(), NO_DEP);
    Array2D<flowdir_t>  flowdirs(dem.width(), dem.height(), NO_FLOW);
    Array2D<double>     wtd     (dem.width(), dem.height(), 0);

    auto do_fsm = [&](){
      //Make sure the edges are identifiable as an ocean
      label.set_all(NO_DEP);
      dem.set_edges(-1);
      label.set_edges(OCEAN);

      auto DH = get_depression_hierarchy<double,Topology::D8>(dem, label, flowdirs);
      try {
        fill_spill_merge(dem, label, flowdirs, DH, wtd);
      } catch (const std::exception &e) {
        std::cerr<<"fill_spill_merge failed because of \""<<e.what()<<"\" with width = "<<dem.width()<<" height = "<<dem.height()<<" state = "<<oss.str()<<std::endl;
        throw e;
      }
    };

    //Initially distribute the water
    wtd.set_all(1);
    do_fsm();

    const auto first_wtd = wtd;

    //Distribute it a second time
    do_fsm();

    CHECK_MESSAGE(
      max_array_diff(first_wtd,wtd)<1e-6,
      "Randomized Testing of Repeated FSM failed with width = ", dem.width(), " height = ", dem.height(), " state = ", oss.str()
    );
  }
}

TEST_CASE("Randomized Testing of Repeated FSM"){
  randomized_testing_of_repeated_fsm(number_of_small_tests,  10,  30);
  randomized_testing_of_repeated_fsm(number_of_large_tests, 100, 300);
}



TEST_CASE("PQ Issue"){
  const Array2D<double> topo = {
      {-9, -9, -9, -9, -9, -9, -9, 9, -9},
      {-9,  5,  5,  5,  5,  5,  5, 5, -9},
      {-9,  5,  1,  1,  5,  1,  1, 5, -9},
      {-9,  5,  1,  1,  5,  1,  1, 5, -9},
      {-9,  2,  1,  1,  3,  1,  1, 5, -9},
      {-9,  5,  1,  1,  5,  1,  1, 5, -9},
      {-9,  5,  5,  5,  5,  5,  5, 5, -9},
      {-9, -9, -9, -9, -9, -9, -9, 9, -9}
  };

  Array2D<dh_label_t> labels  (topo.width(), topo.height(), NO_DEP );
  Array2D<flowdir_t>  flowdirs(topo.width(), topo.height(), NO_FLOW);

  labels.set_edges(OCEAN);

  auto deps = get_depression_hierarchy<double, Topology::D8>(topo, labels, flowdirs);

  Array2D<double> wtd(topo.width(), topo.height(), 0);

  wtd(5,5) = 17;

  fill_spill_merge(topo, labels, flowdirs, deps, wtd);
}



TEST_CASE("PQ Issue 2"){
  const Array2D<double> topo = {
      {-9, -9,  -9, -9, -9},
      {-9,  0,   0,  0, -9},
      {-9,  0,  -8,  0, -9},
      {-9,  0,  -8,  0, -9},
      {-9,  0,   0,  0, -9},
      {-9, -9,  -9, -9, -9}
  };

  const Array2D<dh_label_t> labels = {
      {0,  0,   0,  0,  0},
      {0,  0,   0,  0,  0},
      {0,  0,   1,  0,  0},
      {0,  0,   1,  0,  0},
      {0,  0,   0,  0,  0},
      {0,  0,   0,  0,  0}
  };

  const auto pit_cell = topo.xy_to_i(2,2);
  const auto out_cell = topo.xy_to_i(3,3);

  const std::unordered_set<dh_label_t> dep_labels = {1};

  double water_vol = 2.0;

  Array2D<double> wtd(topo.width(), topo.height(), 0.0);

  fill_depressions_with_water(pit_cell, out_cell, dep_labels, water_vol, topo, labels, wtd);
}



void randomized_incremental_vs_big_dump(const int count, const int min_size, const int max_size){
  #pragma omp parallel for
  for(int i=0;i<count;i++){
    std::stringstream oss;

    Array2D<double> dem;
    #pragma omp critical
    {
      oss<<gen;
      dem = random_integer_terrain(gen, min_size, max_size);
      std::cerr<<"Randomized Incremental vs Big Dump #"<<i<<std::endl;
    }

    Array2D<dh_label_t> label   (dem.width(), dem.height(), NO_DEP);
    Array2D<flowdir_t>  flowdirs(dem.width(), dem.height(), NO_FLOW);
    Array2D<double>     wtd     (dem.width(), dem.height(), 0);

    //Make sure the edges are identifiable as an ocean
    label.set_all(NO_DEP);
    dem.set_edges(-1);
    label.set_edges(OCEAN);

    auto DH = get_depression_hierarchy<double,Topology::D8>(dem, label, flowdirs);

    //Initially distribute the water
    wtd.set_all(1);
    fill_spill_merge(dem, label, flowdirs, DH, wtd);

    const auto big_dump_wtd = wtd;

    wtd.set_all(0);
    for(int i=0;i<10;i++){
      for(auto i=wtd.i0();i<wtd.size();i++){
        wtd(i) += 0.1;
      }
      fill_spill_merge(dem, label, flowdirs, DH, wtd);
    }


    REQUIRE_MESSAGE(
      max_array_diff(big_dump_wtd,wtd)<1e-6,
      "Randomized Testing of Repeated FSM failed with width = ", dem.width(), " height = ", dem.height(), " state = ", oss.str()
    );
  }
}

TEST_CASE("Randomized Testing of Incremental FSM vs Big Dump"){
  randomized_incremental_vs_big_dump(number_of_small_tests,  10,  30);
  randomized_incremental_vs_big_dump(number_of_large_tests, 100, 300);
}



void randomized_mass_conservation(const int count, const int min_size, const int max_size){
  #pragma omp parallel for
  for(int i=0;i<count;i++){
    std::stringstream oss;
    std::uniform_real_distribution<double> surface_amount_dist(0,1);

    Array2D<double> dem;
    double surface_water_amount;
    #pragma omp critical
    {
      oss<<gen;
      dem = random_integer_terrain(gen, min_size, max_size);
      surface_water_amount = surface_amount_dist(gen);
      std::cerr<<"randomized_mass_conservation #"<<i<<std::endl;
    }

    Array2D<dh_label_t> label   (dem.width(), dem.height(), NO_DEP);
    Array2D<flowdir_t>  flowdirs(dem.width(), dem.height(), NO_FLOW);
    Array2D<double>     wtd     (dem.width(), dem.height(), surface_water_amount);

    //Make sure the edges are identifiable as an ocean
    dem.set_edges(-1);
    label.set_edges(OCEAN);

    auto DH = get_depression_hierarchy<double,Topology::D8>(dem, label, flowdirs);

    fill_spill_merge(dem, label, flowdirs, DH, wtd);

    double sum = 0;
    for(auto i=wtd.i0();i<wtd.size();i++){
      sum += wtd(i);
    }

    sum += DH.at(OCEAN).water_vol;

    REQUIRE_MESSAGE(
      sum==doctest::Approx(surface_water_amount*wtd.size()),
      "Randomized Testing of Repeated FSM failed with width = ", dem.width(), " height = ", dem.height(), " state = ", oss.str()
    );
  }
}

TEST_CASE("randomized_mass_conservation"){
  randomized_mass_conservation(number_of_small_tests,  10,  30);
  randomized_mass_conservation(number_of_large_tests, 100, 300);
}

#ifdef RICHDEM_USE_BOOST_SERIALIZATION
TEST_CASE("DH serialization"){
  auto dem = generate_perlin_terrain(100, 123456);

  // Make DH
  Array2D<dh_label_t> labels  (dem.width(), dem.height(), NO_DEP );
  Array2D<flowdir_t>  flowdirs(dem.width(), dem.height(), NO_FLOW);
  dem.set_edges(-1);
  labels.set_edges(OCEAN);
  auto deps = get_depression_hierarchy<double,Topology::D8>(dem, labels, flowdirs);

  // Run FSM
  Array2D<double> wtd(dem.width(), dem.height(), 100);
  fill_spill_merge(dem, labels, flowdirs, deps, wtd);

  // Serialize
  const auto tmpdir = std::filesystem::temp_directory_path();
  const auto tmpfile = tmpdir / "serialized_array2d";

  {
    std::ofstream ofs(tmpfile);
    boost::archive::binary_oarchive oa(ofs);
    oa << deps << dem << labels << flowdirs << wtd;
  }

  DepressionHierarchy<double> recovered_deps;
  Array2D<double> recovered_dem;
  Array2D<dh_label_t> recovered_labels;
  Array2D<flowdir_t> recovered_flowdirs;
  Array2D<double> recovered_wtd;
  {
    std::ifstream ifs(tmpfile);
    boost::archive::binary_iarchive ia(ifs);
    ia >> recovered_deps >> recovered_dem >> recovered_labels >> recovered_flowdirs >> recovered_wtd;
  }

  for(size_t i=0;i<deps.size();i++){
    CHECK(deps.at(i).pit_cell == recovered_deps.at(i).pit_cell);
    CHECK(deps.at(i).out_cell == recovered_deps.at(i).out_cell);
    CHECK(deps.at(i).parent == recovered_deps.at(i).parent);
    CHECK(deps.at(i).odep == recovered_deps.at(i).odep);
    CHECK(deps.at(i).geolink == recovered_deps.at(i).geolink);
    CHECK(deps.at(i).pit_elev == recovered_deps.at(i).pit_elev);
    CHECK(deps.at(i).out_elev == recovered_deps.at(i).out_elev);
    CHECK(deps.at(i).lchild == recovered_deps.at(i).lchild);
    CHECK(deps.at(i).rchild == recovered_deps.at(i).rchild);
    CHECK(deps.at(i).ocean_parent == recovered_deps.at(i).ocean_parent);
    CHECK(deps.at(i).ocean_linked == recovered_deps.at(i).ocean_linked);
    CHECK(deps.at(i).dep_label == recovered_deps.at(i).dep_label);
    CHECK(deps.at(i).cell_count == recovered_deps.at(i).cell_count);
    CHECK(equal_or_both_nan(deps.at(i).dep_vol, recovered_deps.at(i).dep_vol));
    CHECK(deps.at(i).water_vol == recovered_deps.at(i).water_vol);
    CHECK(deps.at(i).total_elevation == recovered_deps.at(i).total_elevation);
  }
  CHECK(dem == recovered_dem);
  CHECK(labels == recovered_labels);
  CHECK(flowdirs == recovered_flowdirs);
  CHECK(wtd == recovered_wtd);
}
#endif



TEST_CASE("Radix heap takes negative zero as zero"){
  //-0.0 equals 0.0, so it may be pushed after 0.0 has been popped
  radix_heap::pair_radix_heap<float, int> pq;
  pq.push( 0.0f, 1);
  pq.push( 1.0f, 2);
  CHECK(pq.top_value()==1);
  pq.pop();
  pq.push(-0.0f, 3);
  CHECK(pq.top_value()==3);
  pq.pop();
  CHECK(pq.top_value()==2);
}



TEST_CASE("Depression hierarchy takes negative zero as zero"){
  //Two DEMs whose cells are equal, since -0.0==0.0, have the same hierarchy
  std::mt19937 gen(1);
  const float values[] = {-0.0f, 0.0f, 0.0f, 1, 2, -1};
  for(int t=0;t<1000;t++){
    Array2D<float> with_negative_zero(6, 5, 0);
    Array2D<float> without(6, 5, 0);
    for(auto i=without.i0();i<without.size();i++){
      const float v = values[gen()%6];
      with_negative_zero(i) = v;
      without(i)            = (v==0) ? 0.0f : v;
    }

    Array2D<dh_label_t> labels1  (6, 5, NO_DEP ), labels2  (6, 5, NO_DEP );
    Array2D<flowdir_t>  flowdirs1(6, 5, NO_FLOW), flowdirs2(6, 5, NO_FLOW);
    labels1.set_edges(OCEAN);
    labels2.set_edges(OCEAN);

    const auto deps1 = get_depression_hierarchy<float, Topology::D8>(with_negative_zero, labels1, flowdirs1);
    const auto deps2 = get_depression_hierarchy<float, Topology::D8>(without,            labels2, flowdirs2);

    REQUIRE(deps1.size()==deps2.size());
    REQUIRE(labels1==labels2);
    REQUIRE(flowdirs1==flowdirs2);
  }
}



TEST_CASE("Containing depression is the one found by walking up the hierarchy"){
  //ContainingDepressionFinder skips up the hierarchy. It must find the same
  //depression as going up one parent at a time.
  std::mt19937_64 rng(42);
  int64_t cells_contained = 0;
  int64_t max_steps       = 0;
  for(int t=0;t<50;t++){
    Array2D<double> dem = (t%2==0) ? random_terrain(rng, 30, 150) : random_integer_terrain(rng, 30, 150);
    dem.set_edges(-1);

    Array2D<dh_label_t> label   (dem.width(), dem.height(), NO_DEP);
    Array2D<flowdir_t>  flowdirs(dem.width(), dem.height(), NO_FLOW);
    label.set_edges(OCEAN);

    const auto deps = get_depression_hierarchy<double, Topology::D8>(dem, label, flowdirs);
    const ContainingDepressionFinder<double> containing_depression(deps);

    for(auto i=dem.i0();i<dem.size();i++){
      auto    expected = label(i);
      int64_t steps    = 0;
      while(expected!=OCEAN && dem(i)>deps.at(expected).out_elev){
        expected = deps.at(expected).ocean_parent ? OCEAN : deps.at(expected).parent;
        steps++;
      }
      REQUIRE(containing_depression(label(i), dem(i))==expected);
      cells_contained += (expected!=OCEAN);
      max_steps        = std::max(max_steps, steps);
    }
  }
  //The test means something only if cells are contained and the hierarchy is deep
  CHECK(cells_contained>1000);
  CHECK(max_steps>=5);
}
