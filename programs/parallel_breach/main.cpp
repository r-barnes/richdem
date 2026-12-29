#include "tiled_program.hpp"

#include <richdem/tiled/breach_depressions.hpp>
#include <richdem/tiled/fill_depressions.hpp>

#include <cstdint>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

using namespace richdem;

namespace {

//The same for each process, since each has the same arguments
tiled::BreachOptions options;
bool fill = false;

}

template<class T>
struct BreachDepressionsInTile {
  //Only one of the members of these is used in each round
  struct Summary {
    tiled::TreeSummary<T> tree;
    tiled::ChannelSummary<T> channels;
    tiled::CarveSummary<T> carving;
    tiled::FillSummary<T> filling;

    template<class Archive>
    void serialize(Archive &ar){ ar(tree, channels, carving, filling); }
  };
  struct Solution {
    tiled::TreeSolution<T> tree;
    tiled::ChannelSolution<T> channels;
    tiled::CarveSolution<T> carving;
    std::vector<T> levels;

    template<class Archive>
    void serialize(Archive &ar){ ar(tree, channels, carving, levels); }
  };

  Array2D<T> dem;
  Array2D<uint8_t> drains;
  Array2D<tiled::watershed_t> watersheds;

  static int rounds(){ return fill ? 4 : 3; }

  Summary summarize(Array2D<T> input){
    Summary ret;
    dem      = std::move(input);
    ret.tree = tiled::summarize_tree<Topology::D8>(dem, drains);
    return ret;
  }

  Summary proceed(const int round, const Solution &solution){
    Summary ret;
    if(round==0){
      tiled::finish_tree<Topology::D8>(dem, drains, solution.tree);
      ret.channels = tiled::summarize_channels(dem, drains, solution.tree, options);
    } else if(round==1){
      ret.carving = tiled::summarize_carving(dem, drains, solution.channels, options);
    } else {
      tiled::finish_carving(dem, drains, solution.carving, options);
      drains      = Array2D<uint8_t>();
      ret.filling = tiled::summarize_fill<Topology::D8>(dem, watersheds);
    }
    return ret;
  }

  static std::vector<Solution> solve(const int round, const std::vector<Summary> &tiles, const int grid_width){
    std::vector<Solution> ret(tiles.size());
    //Pass one member of each summary to `f` and put the results into a member of `ret`
    const auto solve_with = [&](const auto summary, const auto solution, const auto f){
      std::vector<std::decay_t<decltype(tiles[0].*summary)>> summaries;
      for(const auto &tile: tiles)
        summaries.push_back(tile.*summary);
      auto solutions = f(summaries);
      for(size_t t=0;t<tiles.size();t++)
        ret[t].*solution = std::move(solutions[t]);
    };
    if(round==0){
      solve_with(&Summary::tree, &Solution::tree, [&](const auto &s){ return tiled::solve_tree<Topology::D8>(s, grid_width); });
    } else if(round==1){
      solve_with(&Summary::channels, &Solution::channels, [&](const auto &s){ return tiled::solve_channels(s, grid_width, options); });
    } else if(round==2){
      solve_with(&Summary::carving, &Solution::carving, [&](const auto &s){ return tiled::solve_carving(s, grid_width, options); });
    } else {
      solve_with(&Summary::filling, &Solution::levels, [&](const auto &s){ return tiled::solve_fill<Topology::D8>(s, grid_width); });
    }
    return ret;
  }

  Array2D<T> finish(const Solution &solution){
    if(fill){
      tiled::finish_fill(dem, watersheds, solution.levels);
    } else {
      tiled::finish_carving(dem, drains, solution.carving, options);
    }
    return std::move(dem);
  }

  template<class F>
  void for_grids(const F f){
    f(dem);
    f(drains);
    f(watersheds);
  }
};

///Read a non-negative number, all of which must be valid
double parse_number(const std::string &value){
  size_t used = 0;
  double ret  = -1;
  try {
    ret = std::stod(value, &used);
  } catch (const std::logic_error &){}
  if(used!=value.size() || !(ret>=0)){
    throw tiled_program::UsageError("Expected a non-negative number, not '"+value+"'.");
  }
  return ret;
}

int main(int argc, char **argv){
  const std::vector<tiled_program::Flag> flags = {
    {"--max-depth", "D", "Don't lower any cell by more than this. Default: no limit.", [](const std::string &value){
      options.depth = parse_number(value);
    }},
    {"--max-length", "L", "Don't lower more than this many cells for each depression. Default: no limit.", [](const std::string &value){
      const double length = parse_number(value);
      if(length>=tiled::BreachOptions::UNLIMITED || length!=static_cast<uint32_t>(length)){
        throw tiled_program::UsageError("The length must be a whole number less than 2^32-1, not '"+value+"'.");
      }
      options.length = static_cast<uint32_t>(length);
    }},
    {"--all-or-nothing", "", "Leave depressions alone if the limits prevent draining them completely.", [](const std::string &){
      options.partial = false;
    }},
    {"--gradient", "G", "How far channels fall with each cell. Requires floating-point elevations. Default: channels are flat.", [](const std::string &value){
      options.gradient = parse_number(value);
    }},
    {"--fill", "", "Fill whatever remains of depressions afterwards.", [](const std::string &){
      fill = true;
    }}
  };
  return run_tiled_program<BreachDepressionsInTile>(
    argc, argv,
    "Parallel depression breaching with limits",
    "Lindsay, J.B., 2016. Efficient hybrid breaching-filling sink removal methods for flow path enforcement in digital elevation models. Hydrological Processes 30, 846-857. doi:10.1002/hyp.10648\n"
    "C Barnes, R., 2017. Parallel non-divergent flow accumulation for trillion cell digital elevation models on desktops or clusters. Environmental Modelling & Software 92, 202-212. doi:10.1016/j.envsoft.2017.02.022",
    flags
  );
}
