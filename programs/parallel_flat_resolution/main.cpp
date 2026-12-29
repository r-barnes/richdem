#include "tiled_program.hpp"

#include <richdem/tiled/flat_resolution.hpp>

#include <cstdint>
#include <utility>
#include <vector>

using namespace richdem;

template<class T>
struct ResolveFlatsInTile {
  using Summary  = tiled::FlatSummary<T>;
  using Solution = tiled::FlatSolution<T>;

  Array2D<T> dem;

  Summary summarize(Array2D<T> input){
    dem = std::move(input);
    return tiled::summarize_flats(dem);
  }

  //Making the summary is the slowest part of the algorithm, so don't do it twice
  void reload(Array2D<T> input){
    dem = std::move(input);
  }

  static std::vector<Solution> solve(const std::vector<Summary> &tiles, const int grid_width){
    return tiled::solve_flats(tiles, grid_width);
  }

  Array2D<uint8_t> finish(const Solution &solution){
    Array2D<uint8_t> flowdirs;
    tiled::finish_flats(dem, solution, flowdirs);
    return flowdirs;
  }

  template<class F>
  void for_grids(const F f){
    f(dem);
  }
};

int main(int argc, char **argv){
  return run_tiled_program<ResolveFlatsInTile>(
    argc, argv,
    "Parallel D8 flow directions with Barnes (2014) flat resolution",
    "Barnes, R., Lehman, C., Mulla, D., 2014a. An efficient assignment of drainage direction over flat surfaces in raster digital elevation models. Computers & Geosciences 62, 128–135. doi:10.1016/j.cageo.2013.01.009"
  );
}
