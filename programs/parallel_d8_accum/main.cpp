#include "tiled_program.hpp"

#include <richdem/tiled/flow_accumulation.hpp>

#include <utility>
#include <vector>

using namespace richdem;

template<class T>
struct AccumulateFlowInTile {
  using Summary  = tiled::AccumulationSummary;
  using Solution = std::vector<double>;

  Array2D<T> flowdirs;
  Array2D<double> accum;

  Summary summarize(Array2D<T> input){
    flowdirs = std::move(input);
    return tiled::SummarizeAccumulation(flowdirs, accum);
  }

  static std::vector<Solution> solve(const std::vector<Summary> &tiles, const int grid_width){
    return tiled::SolveAccumulation(tiles, grid_width);
  }

  Array2D<double> finish(const Solution &entering){
    tiled::FinishAccumulation(flowdirs, accum, entering);
    accum.setNoData(ACCUM_NO_DATA);
    for(auto i=accum.i0();i<accum.size();i++)
      if(flowdirs.isNoData(i)){
        accum(i) = ACCUM_NO_DATA;
      }
    return std::move(accum);
  }

  template<class F>
  void forGrids(const F f){
    f(flowdirs);
    f(accum);
  }
};

int main(int argc, char **argv){
  return TiledProgram<AccumulateFlowInTile>(
    argc, argv,
    "Barnes (2017) Parallel Non-divergent Flow Accumulation",
    "Barnes, R., 2017. Parallel non-divergent flow accumulation for trillion cell digital elevation models on desktops or clusters. Environmental Modelling & Software 92, 202-212. doi:10.1016/j.envsoft.2017.02.022"
  );
}
