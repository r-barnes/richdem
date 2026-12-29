#include "tiled_program.hpp"

#include <richdem/tiled/fill_depressions.hpp>

#include <utility>
#include <vector>

using namespace richdem;

template<class T>
struct FillDepressionsInTile {
  using Summary  = tiled::FillSummary<T>;
  using Solution = std::vector<T>;

  Array2D<T> dem;
  Array2D<tiled::watershed_t> watersheds;

  Summary summarize(Array2D<T> input){
    dem = std::move(input);
    return tiled::summarize_fill<Topology::D8>(dem, watersheds);
  }

  static std::vector<Solution> solve(const std::vector<Summary> &tiles, const int grid_width){
    return tiled::solve_fill<Topology::D8>(tiles, grid_width);
  }

  Array2D<T> finish(const Solution &levels){
    tiled::finish_fill(dem, watersheds, levels);
    return std::move(dem);
  }

  template<class F>
  void for_grids(const F f){
    f(dem);
    f(watersheds);
  }
};

int main(int argc, char **argv){
  return run_tiled_program<FillDepressionsInTile>(
    argc, argv,
    "Barnes (2016) Parallel Priority-Flood",
    "Barnes, R., 2016. Parallel priority-flood depression filling for trillion cell digital elevation models on desktops or clusters. Computers & Geosciences 96, 56-68. doi:10.1016/j.cageo.2016.07.001"
  );
}
