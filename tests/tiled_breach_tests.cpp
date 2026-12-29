#include "doctest.h"

#include <richdem/common/array2d.hpp>
#include <richdem/common/disjoint_dense_int_set.hpp>
#include <richdem/depressions/depressions.hpp>
#include <richdem/depressions/lindsay2016.hpp>
#include <richdem/flowmet/elevation_drop.hpp>
#include <richdem/interface.hpp>
#include <richdem/tiled/breach_depressions.hpp>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <optional>
#include <random>
#include <set>
#include <tuple>
#include <type_traits>
#include <vector>

using namespace richdem;
using tiled::BreachOptions;

namespace {

///Where each cell drains to, or -1 for the ocean. This is Prim's algorithm.
template<Topology topo, class T>
std::vector<int> simple_drainage_tree(const Array2D<T> &dem){
  constexpr int step = topo==Topology::D8 ? 1 : 2;
  const int width    = dem.width();

  //Elevation, slope, the edge's first cell in row-major order, and its other cell; then,
  //the cell which the edge leads to and the one it comes from
  using Edge = std::tuple<double, double, int, int, int, int>;
  std::set<Edge> open;
  std::vector<int> next(dem.size(), -2);

  const auto visit = [&](const int c, const int to){
    next[c] = to;
    for(int n=1;n<=8;n+=step){
      const int x = c%width+d8x[n];
      const int y = c/width+d8y[n];
      if(!dem.in_grid(x,y) || dem.is_no_data(x,y)){
        continue;
      }
      const int o       = y*width+x;
      const double a    = dem(c);
      const double b    = dem(o);
      const double drop = std::abs(a-b)/((n%2==0) ? std::sqrt(2.) : 1);
      //Directions of 5-8 are in a different order from the cells they lead to
      const int direction = o>c ? n : n+4;
      open.emplace(std::max(a,b), -drop, std::min(c,o), direction, o, c);
    }
  };

  for(int c=0;c<static_cast<int>(dem.size());c++){
    if(dem.is_no_data(c)){
      continue;
    }
    bool by_ocean = false;
    for(int n=1;n<=8;n+=step){
      const int x = c%width+d8x[n];
      const int y = c/width+d8y[n];
      by_ocean    = by_ocean || !dem.in_grid(x,y) || dem.is_no_data(x,y);
    }
    if(by_ocean){
      next[c] = -1;
    }
  }
  for(int c=0;c<static_cast<int>(dem.size());c++)
    if(next[c]==-1){
      visit(c, -1);
    }
  while(!open.empty()){
    const auto e = *open.begin();
    open.erase(open.begin());
    if(next[std::get<4>(e)]==-2){
      visit(std::get<4>(e), std::get<5>(e));
    }
  }
  return next;
}

///Breaching according to its definition: try every level until one of them works
template<Topology topo, class T>
Array2D<T> simple_breach(const Array2D<T> &dem, const BreachOptions &options, const double level_step, const double gradient){
  constexpr int step = topo==Topology::D8 ? 1 : 2;
  const int width    = dem.width();
  const auto next    = simple_drainage_tree<topo>(dem);

  auto ret = dem;
  std::vector<bool> visited(dem.size(), false);
  for(int c0=0;c0<static_cast<int>(dem.size());c0++){
    if(dem.is_no_data(c0) || visited[c0]){
      continue;
    }

    //Find out whether water can leave this flat area by moving downwards
    bool stuck = true;
    std::vector<int> open = {c0};
    visited[c0] = true;
    while(!open.empty()){
      const int c = open.back();
      open.pop_back();
      for(int n=1;n<=8;n+=step){
        const int x = c%width+d8x[n];
        const int y = c/width+d8y[n];
        if(!dem.in_grid(x,y) || dem.is_no_data(x,y) || dem(x,y)<dem(c)){
          stuck = false;
        } else if(dem(x,y)==dem(c) && !visited[y*width+x]){
          visited[y*width+x] = true;
          open.push_back(y*width+x);
        }
      }
    }
    if(!stuck){
      continue;
    }

    //The channel starts from where water leaves the flat area
    int pit = c0;
    while(dem(next[pit])==dem(pit))
      pit = next[pit];

    for(double pit_level=std::ceil(dem(c0)/level_step)*level_step;;pit_level+=level_step){
      std::vector<double> levels;
      double level = pit_level;
      std::vector<int> channel;
      bool too_deep = false;
      for(int c=pit;c!=-1;c=next[c],level-=gradient){
        if(dem(c)>level){
          channel.push_back(c);
          levels.push_back(level);
          too_deep = too_deep || dem(c)-level>options.depth;
        } else if(!channel.empty()){
          break;
        }
        //Water has reached lower ground without a channel
        if(channel.empty() && (next[c]==-1 || dem(next[c])<dem(c))){
          break;
        }
      }
      if(too_deep || channel.size()>options.length){
        if(!options.partial){
          break;
        }
        continue;
      }
      for(size_t i=0;i<channel.size();i++)
        ret(channel[i]) = std::min<double>(ret(channel[i]), levels[i]);
      break;
    }
  }
  return ret;
}

///Splits `length` into random pieces and returns where each begins, plus the end
std::vector<int> random_cuts(const int length, std::mt19937 &gen){
  const int most        = 1+gen()%12;
  std::vector<int> cuts = {0};
  while(cuts.back()<length)
    cuts.push_back(std::min<int>(length, cuts.back()+1+gen()%most));
  return cuts;
}

template<Topology topo, class T>
Array2D<T> breach_tiles(
  const Array2D<T> &dem, const std::vector<int> &xs, const std::vector<int> &ys, const std::vector<bool> &missing, const BreachOptions &options
){
  const int grid_width = xs.size()-1;
  const size_t count   = missing.size();
  std::vector<Array2D<T>> tiles(count);
  std::vector<Array2D<uint8_t>> drains(count);

  std::vector<tiled::TreeSummary<T>> tree(count);
  for(size_t t=0;t<count;t++){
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
    tree[t] = tiled::summarize_tree<topo>(tiles[t], drains[t]);
    CHECK(tree[t].undecided.size()<=tree[t].size.perimeter());
  }
  const auto tree_solution = tiled::solve_tree<topo>(tree, grid_width);

  std::vector<tiled::ChannelSummary<T>> channels(count);
  for(size_t t=0;t<count;t++){
    if(missing[t]){
      continue;
    }
    tiled::finish_tree<topo>(tiles[t], drains[t], tree_solution[t]);
    channels[t] = tiled::summarize_channels(tiles[t], drains[t], tree_solution[t], options);
    if(options.length==BreachOptions::UNLIMITED){
      for(const auto &p: channels[t].passages)
        CHECK(p.channels.size()+p.outflow.size()<=2);
    }
  }
  const auto channel_solution = tiled::solve_channels(channels, grid_width, options);

  std::vector<tiled::CarveSummary<T>> carving(count);
  for(size_t t=0;t<count;t++)
    if(!missing[t]){
      carving[t] = tiled::summarize_carving(tiles[t], drains[t], channel_solution[t], options);
    }
  const auto carving_solution = tiled::solve_carving(carving, grid_width, options);

  auto ret = dem;
  for(size_t t=0;t<count;t++){
    if(missing[t]){
      continue;
    }
    tiled::finish_carving(tiles[t], drains[t], carving_solution[t], options);
    for(int y=0;y<tiles[t].height();y++)
    for(int x=0;x<tiles[t].width();x++)
      ret(xs[t%grid_width]+x, ys[t/grid_width]+y) = tiles[t](x,y);
  }
  return ret;
}

///Noise, smooth hills, or winding valleys
template<class T>
Array2D<T> random_terrain(const int width, const int height, std::mt19937 &gen){
  Array2D<T> dem(width, height, 0);
  const int kind   = gen()%3;
  const int relief = 2+gen()%40;
  const double fx = 0.2+(gen()%100)/80., fy = 0.2+(gen()%100)/80., phase = gen()%7;
  for(int y=0;y<height;y++)
  for(int x=0;x<width;x++){
    int z = gen()%relief;
    if(kind==1){
      z = 45+20*std::sin(fx*x+phase)*std::cos(fy*y)+20*std::sin(0.3*(x+y)+phase)+gen()%3;
    }
    if(kind==2){ //Walls with gaps
      z = 10+gen()%3+((y%3==0 && gen()%8!=0) ? 60 : 0)+((y%6<3) ? x : width-x)/2;
    }
    dem(x,y) = 1+z;
  }
  return dem;
}

BreachOptions random_limits(std::mt19937 &gen){
  BreachOptions options;
  if(gen()%4!=0){
    options.depth = (gen()%60)/2.;
  }
  if(gen()%3!=0){
    options.length = gen()%(gen()%2 ? 6 : 40);
  }
  options.partial = gen()%3!=0;
  return options;
}

template<class T>
int count_differences(const Array2D<T> &a, const Array2D<T> &b){
  int differences = 0;
  for(auto i=a.i0();i<a.size();i++)
    differences += a.is_no_data(i) ? !b.is_no_data(i) : a(i)!=b(i);
  return differences;
}

template<Topology topo, class T>
void check_tiled_breach(){
  std::mt19937 gen(44);
  const std::vector<T> no_datas = {
    std::numeric_limits<T>::lowest(),
    std::numeric_limits<T>::max(),
    std::is_floating_point_v<T> ? std::numeric_limits<T>::quiet_NaN() : T(30)
  };

  int lowered       = 0;
  int limits_matter = 0;
  int sloping       = 0;
  for(int rep=0;rep<1500;rep++){
    const int width     = 1+gen()%35;
    const int height    = 1+gen()%35;
    const T no_data     = no_datas[gen()%3];
    const int hole_odds = std::vector<int>{0, 0, 10, 100}[gen()%4];
    auto options         = random_limits(gen);
    CAPTURE(rep);
    CAPTURE(options.depth);
    CAPTURE(options.length);
    CAPTURE(options.partial);

    auto dem = random_terrain<T>(width, height, gen);
    if(gen()%5!=0){
      dem.set_no_data(no_data);
    } else {
      dem.clear_no_data();
    }
    const auto xs = random_cuts(width,  gen);
    const auto ys = random_cuts(height, gen);
    std::vector<bool> missing((xs.size()-1)*(ys.size()-1), false);
    if(dem.has_no_data()){
      if(hole_odds>0){
        for(auto i=dem.i0();i<dem.size();i++)
          if(gen()%hole_odds==0){
            dem(i) = no_data;
          }
      }
      if(gen()%3==0){
        for(size_t t=0;t<missing.size();t++){
          missing[t] = gen()%8==0;
          if(missing[t]){
            for(int y=ys[t/(xs.size()-1)];y<ys[t/(xs.size()-1)+1];y++)
            for(int x=xs[t%(xs.size()-1)];x<xs[t%(xs.size()-1)+1];x++)
              dem(x,y) = no_data;
          }
        }
      }
    }

    //What gradients and levels are rounded to
    double gradient = 0;
    double unit     = std::is_integral_v<T> ? 1 : 0.5;
    if(!std::is_integral_v<T> && gen()%3!=0){
      const auto choice = gen()%4;
      options.gradient  = std::vector<double>{0.5, 1, 1.25, 3}[choice];
      gradient          = std::vector<double>{0.5, 1, 1.5,  3}[choice];
      unit              = std::vector<double>{0.25, 0.5, 0.5, 1}[choice];
      for(auto i=dem.i0();i<dem.size();i++)
        if(!dem.is_no_data(i)){
          dem(i) += (gen()%8)/T(8);
        }
    }
    CAPTURE(options.gradient);

    const auto expected = simple_breach<topo>(dem, options, unit, gradient);
    auto whole          = dem;
    tiled::breach_depressions_with_limits<topo>(whole, options);
    REQUIRE(count_differences(expected, whole)==0);
    REQUIRE(count_differences(expected, breach_tiles<topo>(dem, xs, ys, missing, options))==0);

    for(auto i=dem.i0();i<dem.size();i++){
      if(dem.is_no_data(i)){
        continue;
      }
      CHECK(whole(i)<=dem(i));
      CHECK(static_cast<double>(dem(i))-static_cast<double>(whole(i))<=options.depth);
      lowered += whole(i)!=dem(i);
    }

    if(gradient>0){
      const auto next = simple_drainage_tree<topo>(dem);
      for(auto i=dem.i0();i<dem.size();i++)
        if(!dem.is_no_data(i) && whole(i)!=dem(i) && next[i]!=-1){
          CHECK(whole(i)-whole(next[i])>=gradient);
          sloping++;
        }
    }

    auto complete = dem;
    tiled::breach_depressions_with_limits<topo>(complete, {});
    limits_matter += count_differences(whole, complete)>0;
    CHECK(!has_depressions<T>(
      {complete.data(), width, height}, dem.has_no_data() ? NoData<T>(no_data) : std::nullopt, topo
    ));
  }
  //Make sure that the tests test something
  CHECK(lowered>10000);
  CHECK(limits_matter>300);
  if(!std::is_integral_v<T>){
    CHECK(sloping>3000);
  }
}

///A row of cells through which water has to pass, surrounded by walls
template<class T = int>
Array2D<T> make_valley(const std::vector<int> &elevations){
  Array2D<T> dem(elevations.size(), 3, 1000);
  for(size_t x=0;x<elevations.size();x++)
    dem(x,1) = elevations[x];
  return dem;
}

std::vector<int> breach_valley(const std::vector<int> &elevations, const BreachOptions &options){
  auto dem = make_valley(elevations);
  tiled::breach_depressions_with_limits<Topology::D8>(dem, options);
  std::vector<int> ret;
  for(size_t x=0;x<elevations.size();x++)
    ret.push_back(dem(x,1));
  return ret;
}

}



TEST_CASE_TEMPLATE("Breaching tiles matches the definition of breaching", T, uint8_t, int16_t, float, double){
  SUBCASE("D8"){ check_tiled_breach<Topology::D8, T>(); }
  SUBCASE("D4"){ check_tiled_breach<Topology::D4, T>(); }
}



TEST_CASE("Breaching with limits"){
  constexpr auto ANY = std::numeric_limits<double>::infinity();
  //The pit is at the far right. Water leaves on the left.
  const std::vector<int> valley = {1, 9, 20, 30, 25, 15, 5, 50};

  CHECK(breach_valley(valley, {})             ==std::vector<int>{1, 5, 5, 5, 5, 5, 5, 50});
  CHECK(breach_valley(valley, {25, 5})        ==std::vector<int>{1, 5, 5, 5, 5, 5, 5, 50});
  CHECK(breach_valley(valley, {ANY, 0})       ==valley);
  CHECK(breach_valley(valley, {0})            ==valley);
  CHECK(breach_valley(valley, {24})           ==std::vector<int>{1, 6, 6, 6, 6, 6, 5, 50});
  CHECK(breach_valley(valley, {10})           ==std::vector<int>{1, 9, 20, 20, 20, 15, 5, 50});
  CHECK(breach_valley(valley, {ANY, 1})       ==std::vector<int>{1, 9, 20, 25, 25, 15, 5, 50});
  CHECK(breach_valley(valley, {ANY, 3})       ==std::vector<int>{1, 9, 15, 15, 15, 15, 5, 50});
  CHECK(breach_valley(valley, {ANY, 4})       ==std::vector<int>{1, 9, 9, 9, 9, 9, 5, 50});
  CHECK(breach_valley(valley, {24, 9, false}) ==valley);
  CHECK(breach_valley(valley, {ANY, 4, false})==valley);
  CHECK(breach_valley(valley, {25, 5, false}) ==std::vector<int>{1, 5, 5, 5, 5, 5, 5, 50});

  auto dem = make_valley(valley);
  CHECK_THROWS_AS(tiled::breach_depressions_with_limits<Topology::D8>(dem, {-1}), std::invalid_argument);
  CHECK_THROWS_AS(tiled::breach_depressions_with_limits<Topology::D8>(dem, {std::nan("")}), std::invalid_argument);
}



TEST_CASE_TEMPLATE("Cells are never lowered beyond the limit", T, int8_t, uint8_t, int64_t, uint64_t, float, double){
  using L = std::numeric_limits<T>;
  CHECK(lowest_allowed<T>(L::max(), std::numeric_limits<double>::infinity())==L::lowest());
  CHECK(lowest_allowed<T>(L::max(), 0)==L::max());
  CHECK(lowest_allowed<T>(L::lowest(), 5)==L::lowest());
  CHECK(lowest_allowed<T>(100, 40)==T(60));
  std::mt19937 gen(45);
  for(int i=0;i<1000;i++){
    const T z          = 100+gen()%20;
    const double depth = std::uniform_real_distribution<>(0, 50)(gen);
    const T lowest     = lowest_allowed<T>(z, depth);
    CHECK(static_cast<double>(z)-static_cast<double>(lowest)<=depth);
    CHECK(static_cast<double>(z)-static_cast<double>(lowest)>=depth-1);
  }
}



TEST_CASE("Constrained breaching matches tiled breaching if there's only one way out"){
  std::mt19937 gen(46);
  int lowered = 0;
  for(int rep=0;rep<3000;rep++){
    //Elevations are distinct so that there aren't several equally good ways out. They come
    //in pairs because Lindsay's algorithm raises pits which are a single cell.
    std::vector<int> valley;
    for(int i=0;i<4+static_cast<int>(gen()%20);i++)
      valley.push_back(1+3*i);
    std::shuffle(valley.begin(), valley.end(), gen);
    std::vector<int> wide;
    for(const auto z: valley)
      wide.insert(wide.end(), 2, z);

    auto options    = random_limits(gen);
    options.partial = true;
    CAPTURE(rep);
    CAPTURE(options.depth);
    CAPTURE(options.length);

    options.gradient = std::vector<double>{0, 0.5, 1.25}[gen()%3];
    CAPTURE(options.gradient);

    const auto dem = make_valley<double>(wide);
    auto tiled     = dem;
    auto lindsay   = dem;
    tiled::breach_depressions_with_limits<Topology::D8>(tiled, options);
    constrained_breaching_lindsay2016<Topology::D8>(lindsay, options.length, options.depth, options.gradient);
    CHECK(count_differences(tiled, lindsay)==0);
    lowered += count_differences(dem, lindsay)>0;
  }
  CHECK(lowered>1000);
}



TEST_CASE("Sloping channels"){
  const std::vector<int> valley = {1, 9, 20, 30, 25, 15, 5, 50};
  const auto breach = [&](const BreachOptions &options, const double offset = 0){
    Array2D<float> dem(valley.size(), 3, 1000+offset);
    for(size_t x=0;x<valley.size();x++)
      dem(x,1) = valley[x]+offset;
    tiled::breach_depressions_with_limits<Topology::D8>(dem, options);
    std::vector<float> ret;
    for(size_t x=0;x<valley.size();x++)
      ret.push_back(dem(x,1)-offset);
    return ret;
  };

  BreachOptions options;
  options.gradient = 0.5;
  CHECK(breach(options)==std::vector<float>{1, 2.5, 3, 3.5, 4, 4.5, 5, 50});
  options.depth = 26.5;
  CHECK(breach(options)==std::vector<float>{1, 2.5, 3, 3.5, 4, 4.5, 5, 50});
  options.depth = 26; //The pit's level is 5.5
  CHECK(breach(options)==std::vector<float>{1, 3, 3.5, 4, 4.5, 5, 5, 50});
  options.partial = false;
  CHECK(breach(options)==std::vector<float>(valley.begin(), valley.end()));

  //Channels never have flat parts, even if the gradient isn't a round number
  options = {};
  for(const double gradient: {0.0011, 0.01, 0.1, 0.3}){
    options.gradient  = gradient;
    const auto result = breach(options, 7000.123);
    for(size_t x=1;x<6;x++)
      CHECK(result[x]<result[x+1]);
  }
  options.gradient = 0.0001;
  CHECK_THROWS_AS(breach(options, 7000.123), std::invalid_argument);
  options.gradient = -1;
  CHECK_THROWS_AS(breach(options), std::invalid_argument);

  options.gradient = 1;
  auto integers    = make_valley(valley);
  CHECK_THROWS_AS(tiled::breach_depressions_with_limits<Topology::D8>(integers, options), std::invalid_argument);
}



TEST_CASE("DisjointDenseIntSet"){
  //The depression hierarchy needs merged sets to be represented by the one it chooses,
  //regardless of how many sets have already been merged into either of them
  std::mt19937 gen(47);
  DisjointDenseIntSet merged(50);
  std::vector<uint32_t> expected(50);
  for(uint32_t i=0;i<50;i++)
    expected[i] = i;
  for(uint32_t label=50;label<98;label++){
    const auto a = expected[gen()%50];
    const auto b = expected[gen()%50];
    if(a==b){
      continue;
    }
    merged.merge_a_into_b(a, label);
    merged.merge_a_into_b(b, label);
    for(auto &e: expected)
      if(e==a || e==b){
        e = label;
      }
    for(uint32_t i=0;i<50;i++)
      CHECK(merged.find_set(i)==expected[i]);
  }

  DisjointDenseIntSet unioned(8);
  unioned.union_set(0, 1);
  unioned.union_set(2, 3);
  unioned.union_set(1, 3);
  CHECK(unioned.same_set(0, 2));
  CHECK(!unioned.same_set(0, 4));
}
