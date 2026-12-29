#pragma once

#include <richdem/common/logger.hpp>
#include <richdem/common/array2d.hpp>
#include <richdem/common/grid_cell.hpp>
#include <richdem/common/progress_bar.hpp>
#include <richdem/common/timer.hpp>
#include <richdem/flowmet/elevation_drop.hpp>
#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <vector>

namespace richdem {

enum LindsayCellType {
  UNVISITED,
  VISITED,
  EDGE
};



namespace detail {

///Marks cells from which a path can't continue, such as those at the edge
constexpr uint32_t NO_BACK_LINK = std::numeric_limits<uint32_t>::max();

/**
  @brief Finds the least-cost path from each pit out of its depression

  @param[in,out] &dem    Elevations. Pits are raised to their lowest neighbour.
  @param[in]     breach  `breach(backlinks, pit)` is called for each pit cell, in
                         Priority-Flood order. Following `backlinks` from the pit
                         leads to the edge of the DEM, which is NO_BACK_LINK.
*/
template <Topology topo, class elev_t, class F>
void visit_pits_lindsay2016(Array2D<elev_t> &dem, const F breach){
  static_assert(topo==Topology::D8 || topo==Topology::D4);
  constexpr auto dx = get_dx_for_topology<topo>();
  constexpr auto dy = get_dy_for_topology<topo>();
  constexpr auto nmax = get_nmax_for_topology<topo>();

  Array2D<uint32_t>         backlinks(dem, NO_BACK_LINK);
  Array2D<uint8_t>          visited(dem, false);
  Array2D<uint8_t>          pits(dem, false);
  GridCellZk_low_pq<elev_t> pq;
  ProgressBar               progress;
  Timer                     overall;

  overall.start();

  uint32_t total_pits = 0;

  visited.set_all(LindsayCellType::UNVISITED);

  //Seed the priority queue
  RDLOG_PROGRESS<<"Identifying pits and edge cells...";
  progress.start(dem.size());
  for(int y=0;y<dem.height();y++)
  for(int x=0;x<dem.width();x++){
    ++progress;

    if(dem.is_no_data(x,y)){             //Don't evaluate NoData cells
      continue;
    }

    if(dem.is_edge_cell(x,y)){          //Valid edge cells go on priority-queue
      pq.emplace(x,y,dem(x,y));
      visited(x,y) = LindsayCellType::EDGE;
      continue;
    }

    //Determine if this is an edge cell, gather information used to determine if
    //it is a pit cell
    elev_t lowest_neighbour = std::numeric_limits<elev_t>::max();
    for(int n=1;n<=nmax;n++){
      const int nx = x+dx[n];
      const int ny = y+dy[n];

      //No need for an in_grid check here because edge cells are filtered above

      //Cells which can drain into NoData go on priority-queue as edge cells
      if(dem.is_no_data(nx,ny)){
        pq.emplace(x,y, dem(x,y));
        visited(x,y) = LindsayCellType::EDGE;
        goto nextcell;                //VELOCIRAPTOR
      }

      //Used for identifying the lowest neighbour
      lowest_neighbour = std::min(dem(nx,ny),lowest_neighbour);
    }

    //This is a pit cell if it is lower than any of its neighbours. In this
    //case: raise the cell to be just lower than its lowest neighbour. This
    //makes the breaching/tunneling procedures work better. Since depressions
    //might have flat bottoms, we treat flats as pits. Mark flat/pits as such
    //now.
    if(dem(x,y)<=lowest_neighbour){
      dem(x,y) = lowest_neighbour;
      pits(x,y) = true;
      total_pits++; //TODO: May not need this
    }

    nextcell:;
  }
  progress.stop();


  //The Priority-Flood operation assures that we reach pit cells by passing into
  //depressions over the outlet of minimal elevation on their edge.
  RDLOG_PROGRESS<<"Breaching...";
  progress.start(dem.num_data_cells());
  while(!pq.empty()){
    ++progress;

    const auto c = pq.top();
    pq.pop();

    //This cell is a pit: let's consider doing some breaching
    if(pits(c.x,c.y)){
      breach(backlinks, dem.xy_to_i(c.x,c.y));

      --total_pits;
      if(total_pits==0){
        break;
      }
    }

    //Looks for neighbours which are either unvisited or pits
    for(int n=1;n<=nmax;n++){
      const int nx = c.x+dx[n];
      const int ny = c.y+dy[n];

      if(!dem.in_grid(nx,ny)){
        continue;
      }
      if(dem.is_no_data(nx,ny)){
        continue;
      }
      if(visited(nx,ny)!=LindsayCellType::UNVISITED){
        continue;
      }

      const auto my_e = dem(nx,ny);

      //The neighbour is unvisited. Add it to the queue
      pq.emplace(nx,ny,my_e);
      visited(nx,ny)   = LindsayCellType::VISITED;
      backlinks(nx,ny) = dem.xy_to_i(c.x,c.y);
    }
  }
  progress.stop();

  RDLOG_TIME_USE<<"Wall-time = "<<overall.stop();
}

///Lowers each cell of the path from `pit` to the pit's elevation until reaching a
///cell which is lower than it or the edge of the DEM
template <class elev_t>
void carve_path_lindsay2016(Array2D<elev_t> &dem, const Array2D<uint32_t> &backlinks, const uint32_t pit){
  const elev_t target = dem(pit);
  for(uint32_t c=pit; c!=NO_BACK_LINK && dem(c)>=target; c=backlinks(c))
    dem(c) = target;
}

}

/**
  @brief  Breach every depression
  @author John Lindsay, implementation by Richard Barnes (rbarnes@umn.edu)

    Depression breaching drills a path from a depression's pit cell (its lowest
    point) along the least-cost (Priority-Flood) path to the nearest cell
    outside the depression to have the same or lower elevation.

    To ensure that the breached channels have a gradient, use
    fill_depressions_epsilon_in_place() on the result.

  @param[in,out] &dem   A grid of cell elevations

  @post Water can flow from every cell to the edge of the DEM without going uphill

  @correctness
    The correctness of this command is determined by inspection and unit tests.
*/
template <Topology topo, class elev_t>
void complete_breaching_lindsay2016(Array2D<elev_t> &dem){
  RDLOG_ALG_NAME<<"Lindsay2016: Complete Breaching";
  RDLOG_CITATION<<"Lindsay, J.B., 2016. Efficient hybrid breaching-filling sink removal methods for flow path enforcement in digital elevation models: Efficient Hybrid Sink Removal Methods for Flow Path Enforcement. Hydrological Processes 30, 846--857. doi:10.1002/hyp.10648";
  RDLOG_CONFIG  <<"topology = "<<topology_name(topo);

  detail::visit_pits_lindsay2016<topo>(dem, [&](const auto &backlinks, const uint32_t pit){
    detail::carve_path_lindsay2016(dem, backlinks, pit);
  });
}

/**
  @brief  Breach only those depressions which don't need a long or deep channel
  @author John Lindsay, implementation by Richard Barnes (rbarnes@umn.edu)

    Other depressions remain. To eliminate them, use fill_depressions_in_place() or
    fill_depressions_epsilon_in_place() on the result.

  @param[in,out] &dem        A grid of cell elevations
  @param[in]     max_length  Greatest number of cells in a path, including the pit
  @param[in]     max_depth   Greatest amount by which a cell can be lowered

  @correctness
    The correctness of this command is determined by inspection and unit tests.
*/
template <Topology topo, class elev_t>
void selective_breaching_lindsay2016(Array2D<elev_t> &dem, const uint32_t max_length, const double max_depth){
  RDLOG_ALG_NAME<<"Lindsay2016: Selective Breaching";
  RDLOG_CITATION<<"Lindsay, J.B., 2016. Efficient hybrid breaching-filling sink removal methods for flow path enforcement in digital elevation models: Efficient Hybrid Sink Removal Methods for Flow Path Enforcement. Hydrological Processes 30, 846--857. doi:10.1002/hyp.10648";
  RDLOG_CONFIG  <<"topology = "<<topology_name(topo);
  RDLOG_CONFIG  <<"max_length = "<<max_length;
  RDLOG_CONFIG  <<"max_depth = "<<max_depth;

  //Channels can overlap, so depth has to be measured from the original elevations
  const auto original = dem;

  detail::visit_pits_lindsay2016<topo>(dem, [&](const auto &backlinks, const uint32_t pit){
    const elev_t target = dem(pit);
    uint32_t length = 0;
    for(uint32_t c=pit; c!=detail::NO_BACK_LINK && dem(c)>=target; c=backlinks(c)){
      //Pits are raised beforehand, so their original elevations can be below the target
      const bool too_deep = original(c)>target && elevation_drop(original(c),target)>max_depth;
      if(++length>max_length || too_deep){
        return;
      }
    }
    detail::carve_path_lindsay2016(dem, backlinks, pit);
  });
}

/**
  @brief  Breach each depression as far as limits on its channel permit
  @author John Lindsay, implementation by Richard Barnes (rbarnes@umn.edu)

    The channel drains the depression to the lowest possible level, though no lower than
    its pit, by lowering cells to that level. It begins at the first cell of the pit's
    path which is above the level and ends before the next one which isn't.

    If a depression can't be drained completely, a shallower one remains. To eliminate
    it, use fill_depressions_in_place() or fill_depressions_epsilon_in_place() on the result.

    Lindsay centres channels on the depression's outlet if they'd otherwise be too long.
    Instead, this places them wherever they drain the most water.

  @param[in,out] &dem        A grid of cell elevations
  @param[in]     max_length  Greatest number of cells which a channel can lower
  @param[in]     max_depth   Greatest amount by which a cell can be lowered

  @correctness
    The correctness of this command is determined by inspection and unit tests.
*/
template <Topology topo, class elev_t>
void constrained_breaching_lindsay2016(Array2D<elev_t> &dem, const uint32_t max_length, const double max_depth){
  RDLOG_ALG_NAME<<"Lindsay2016: Constrained Breaching";
  RDLOG_CITATION<<"Lindsay, J.B., 2016. Efficient hybrid breaching-filling sink removal methods for flow path enforcement in digital elevation models: Efficient Hybrid Sink Removal Methods for Flow Path Enforcement. Hydrological Processes 30, 846--857. doi:10.1002/hyp.10648";
  RDLOG_CONFIG  <<"topology = "<<topology_name(topo);
  RDLOG_CONFIG  <<"max_length = "<<max_length;
  RDLOG_CONFIG  <<"max_depth = "<<max_depth;

  if(!(max_depth>=0)){
    throw std::invalid_argument("The depth of channels must be limited to a non-negative number!");
  }

  constexpr elev_t LOWEST = std::numeric_limits<elev_t>::lowest();

  //Elevations before any channels were carved, but after pits were raised. Channels are
  //chosen using these, so they don't depend on the order in which pits are visited.
  Array2D<elev_t> uncarved;

  std::vector<uint32_t> path;
  detail::visit_pits_lindsay2016<topo>(dem, [&](const auto &backlinks, const uint32_t pit){
    if(uncarved.empty()){ //This is the first pit
      uncarved = dem;
    }

    //Elevation of a cell of the path. The end of the path is off the edge of the DEM.
    const auto z = [&](const size_t i){
      return path[i]==detail::NO_BACK_LINK ? LOWEST : uncarved(path[i]);
    };

    //Water rises along the path until it can spill over into the last cell added here
    path.assign(1, pit);
    do {
      path.push_back(backlinks(path.back()));
    } while(path.back()!=detail::NO_BACK_LINK && z(path.size()-1)>=z(path.size()-2));

    //The channel is path[begin,end). Lengthen it one cell at a time. The higher of the
    //cells just outside it is the one which keeps water from draining any lower.
    size_t begin = path.size()-1;
    size_t end   = begin;
    elev_t floor = LOWEST; //Lowest level which respects the limit on depth
    elev_t best  = z(begin-1);
    size_t best_begin = begin;
    size_t best_end   = end;
    while(best>z(0) && best>floor && end-begin<max_length){
      if(z(begin-1)>=z(end)){
        begin--;
        floor = std::max(floor, lowest_allowed(z(begin), max_depth));
      } else {
        floor = std::max(floor, lowest_allowed(z(end), max_depth));
        path.push_back(backlinks(path[end]));
        end++;
      }
      const elev_t level = std::max(floor, std::max(z(begin-1), z(end)));
      if(level<best){
        best       = level;
        best_begin = begin;
        best_end   = end;
      }
    }

    for(size_t i=best_begin;i<best_end;i++)
      dem(path[i]) = std::min(dem(path[i]), best);
  });
}

}
