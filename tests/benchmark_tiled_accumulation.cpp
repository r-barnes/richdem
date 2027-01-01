//Measures how long tiled::finish_accumulation() takes, compared to walking downstream
//from each cell of the perimeter separately, and checks that the results agree.
//
//    cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
//    cmake --build build --target benchmark_tiled_accumulation
//    build/tests/benchmark_tiled_accumulation [TILE_WIDTH...]
//
//Walking takes time proportional to the cube of the width for the `channel` network, so
//it's skipped if there would be too many steps.
#include <richdem/interface.hpp>
#include <richdem/tiled/flow_accumulation.hpp>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <functional>
#include <limits>
#include <random>
#include <string>
#include <vector>

using namespace richdem;

namespace {

///Every row flows into a single channel which winds over the whole tile
Array2D<uint8_t> channel_network(const int n){
  Array2D<uint8_t> dirs(n, n, NO_FLOW);
  dirs.set_no_data(255);
  for(int y=0;y<n;y++){
    dirs(0,y) = 5;
    dirs(1,y) = y<n-1 ? 7 : 5;
  }
  for(int x=2;x<n;x++)
  for(int y=0;y<n;y++)
    dirs(x,y) = x%2==0 ? (y>0 ? 3 : 5) : (y<n-1 ? 7 : 5);
  return dirs;
}

///The middle of a larger terrain with hills and noise, all of which drains
Array2D<uint8_t> terrain_network(const int n){
  const int64_t m = 2*n;
  std::mt19937 gen(1);
  std::vector<float> dem(m*m);
  for(int64_t y=0;y<m;y++)
  for(int64_t x=0;x<m;x++)
    dem[y*m+x] = gen()%1000/50.f+20*std::sin(x*0.01f)*std::cos(y*0.013f)+x*0.02f;
  std::vector<uint8_t> all(m*m);
  flow_directions_least_cost<float>({dem.data(), m, m}, {all.data(), m, m});

  Array2D<uint8_t> dirs(n, n);
  dirs.set_no_data(255);
  for(int y=0;y<n;y++)
  for(int x=0;x<n;x++)
    dirs(x,y) = all[(y+n/2)*m+x+n/2];
  return dirs;
}

///Calls func(i) for each cell downstream of (x,y), including itself
template<class F>
void walk(const Array2D<uint8_t> &dirs, int x, int y, const F func){
  while(true){
    func(dirs.xy_to_i(x,y));
    const int n = dirs(x,y);
    x += d8x[n];
    y += d8y[n];
    if(n==NO_FLOW || !dirs.in_grid(x,y) || dirs.is_no_data(x,y)){
      return;
    }
  }
}

///Least time of several runs, in milliseconds
double measure(const Array2D<double> &before, Array2D<double> &after, const std::function<void(Array2D<double>&)> &func){
  double best = std::numeric_limits<double>::infinity();
  for(int rep=0;rep<3;rep++){
    after = before;
    const auto start = std::chrono::steady_clock::now();
    func(after);
    best = std::min(best, std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now()-start).count());
  }
  return best;
}

///Returns FALSE if the results differ
bool benchmark(const std::string &name, const Array2D<uint8_t> &dirs, const uint32_t entries){
  Array2D<double> before, walked, finished;
  const auto summary = tiled::summarize_accumulation(dirs, before);
  const auto size    = summary.size;

  //Flow can only enter where a neighbouring tile's could: the perimeter
  const uint32_t every = std::max<uint32_t>(1, size.perimeter()/entries);
  std::vector<double> entering(size.perimeter(), 0);
  uint32_t entered = 0;
  for(uint32_t i=0;i<entering.size() && entered<entries;i+=every,entered++)
    entering[i] = 1+i%5; //Integers, so that sums are exact

  const auto for_entries = [&](const auto func){
    size.for_perimeter([&](const int x, const int y){
      const double flow = entering[size.index(x,y)];
      if(flow!=0 && !dirs.is_no_data(x,y)){
        func(x, y, flow);
      }
    });
  };

  constexpr int64_t TOO_MANY = 200'000'000;
  int64_t steps = 0;
  for_entries([&](const int x, const int y, double){
    if(steps<TOO_MANY){
      walk(dirs, x, y, [&](const auto){ steps++; });
    }
  });

  const double ms = measure(before, finished, [&](auto &accum){ tiled::finish_accumulation(dirs, accum, entering); });
  std::printf("%-8s %6lld %8u %12lld", name.c_str(), static_cast<long long>(dirs.width()), entered, static_cast<long long>(steps));
  if(steps>=TOO_MANY){
    std::printf("+ %12s %12.4f\n", "skipped", ms);
    return true;
  }
  const double walk_ms = measure(before, walked, [&](auto &accum){
    for_entries([&](const int x, const int y, const double flow){
      walk(dirs, x, y, [&](const auto i){ accum(i) += flow; });
    });
  });
  const bool same = std::equal(walked.data(), walked.data()+walked.size(), finished.data());
  std::printf("  %12.4f %12.4f%s\n", walk_ms, ms, same ? "" : "  DIFFERENT");
  return same;
}

}

int main(int argc, char **argv){
  std::vector<int> widths;
  for(int i=1;i<argc;i++)
    widths.push_back(std::stoi(argv[i]));
  if(widths.empty()){
    widths = {500, 1000, 2000, 4000};
  }

  bool same = true;
  std::printf("%-8s %6s %8s %12s   %12s %12s\n", "network", "width", "entries", "path cells", "walking (ms)", "finish (ms)");
  for(const int n: widths){
    if(n<4){
      std::fprintf(stderr, "Tiles must be at least 4 cells wide!\n");
      return 1;
    }
    const auto channel = channel_network(n);
    const auto terrain = terrain_network(n);
    const uint32_t perimeter = 4*n-4;
    for(const uint32_t entries: {uint32_t(1), perimeter/100+1, perimeter}){
      same = benchmark("channel", channel, entries) && same;
      same = benchmark("terrain", terrain, entries) && same;
    }
  }
  return same ? 0 : 1;
}
