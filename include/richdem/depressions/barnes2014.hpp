/**
  @file
  @brief Defines all the Priority-Flood algorithms described by Barnes (2014) "Priority-Flood: An Optimal Depression-Filling and Watershed-Labeling Algorithm for Digital Elevation Models".

  Richard Barnes (rbarnes@umn.edu), 2015
*/
#pragma once

#include <richdem/depressions/flood_seeds.hpp>
#include <richdem/common/logger.hpp>
#include <richdem/common/array2d.hpp>
#include <richdem/common/grid_cell.hpp>
#include <richdem/flowmet/d8_flowdirs.hpp>
#include <cmath>
#include <queue>
#include <limits>
#include <stdexcept>
#include <iostream>
#include <cstdlib> //Used for exit

namespace richdem {

/**
  @brief  Determine if a DEM has depressions
  @author Richard Barnes (rbarnes@umn.edu)

    Priority-Flood starts on the edges of the DEM and then works its way
    inwards using a priority queue to determine the lowest cell which has
    a path to the edge. The neighbours of this cell are added to the priority
    queue. If the neighbours are lower than the cell which is adding them, then
    they are part of a depression and the question is answered.

  @param[in]  &elevations   A grid of cell elevations

  @pre
    1. **elevations** contains the elevations of every cell or a value _NoData_
       for cells not part of the DEM. Water can drain into
       these.

  @return True if the DEM contains depressions; otherwise, false.

  @correctness
    The correctness of this command is determined by inspection. (TODO)
*/
template <Topology topo, class elev_t>
bool has_depressions_barnes2014(const Array2D<elev_t> &elevations){
  GridCellZ_pq<elev_t> open;
  ProgressBar progress;

  RDLOG_ALG_NAME<<"has_depressions_barnes2014 (Based on Priority-Flood)";
  RDLOG_CITATION<<"Barnes, R., Lehman, C., Mulla, D., 2014. Priority-flood: An optimal depression-filling and watershed-labeling algorithm for digital elevation models. Computers & Geosciences 62, 117–127. doi:10.1016/j.cageo.2013.04.024";
  RDLOG_CONFIG  <<"topology = "<<topology_name(topo);

  static_assert(topo==Topology::D8 || topo==Topology::D4);
  constexpr auto dx = get_dx_for_topology<topo>();
  constexpr auto dy = get_dy_for_topology<topo>();
  constexpr auto nmax = get_nmax_for_topology<topo>();

  RDLOG_PROGRESS<<"Setting up boolean flood array matrix...";
  Array2D<int8_t> closed(elevations.width(),elevations.height(),false);

  RDLOG_MEM_USE<<"The priority queue will require approximately "
           <<(elevations.width()*2+elevations.height()*2)*((long)sizeof(GridCellZ<elev_t>))/1024/1024
               <<"MB of RAM.";

  RDLOG_PROGRESS<<"Adding perimeter cells to the priority queue...";
  seed_priority_flood<topo>(elevations, closed, [&](const int x, const int y){ open.emplace(x,y,elevations(x,y)); });

  RDLOG_PROGRESS<<"Searching for depressions...";
  progress.start( elevations.size() );
  while(open.size()>0){
    GridCellZ<elev_t> c=open.top();
    open.pop();
    ++progress;

    for(int n=1;n<=nmax;n++){
      int nx = c.x+dx[n];
      int ny = c.y+dy[n];
      if(!elevations.in_grid(nx,ny)){
        continue;
      }
      if(closed(nx,ny)){
        continue;
      }

      closed(nx,ny) = true;
      if(elevations(nx,ny)<elevations(c.x,c.y)){
        RDLOG_TIME_USE<<"Succeeded in    = "<<progress.stop() <<" s";
        RDLOG_MISC<<"Depression found.";
        return true;
      }
      open.emplace(nx,ny,elevations(nx,ny));
    }
  }
  RDLOG_TIME_USE<<"t Succeeded in    = "<<progress.stop() <<" s";
  RDLOG_MISC<<"No depressions found.";
  return false;
}






/**
  @brief  Fills all pits and removes all digital dams from a DEM
  @author Richard Barnes (rbarnes@umn.edu)

    Priority-Flood starts on the edges of the DEM and then works its way
    inwards using a priority queue to determine the lowest cell which has
    a path to the edge. The neighbours of this cell are added to the priority
    queue. If the neighbours are lower than the cell which is adding them, then
    they are raised to match its elevation; this fills depressions.

  @param[in,out]  &elevations   A grid of cell elevations

  @pre
    1. **elevations** contains the elevations of every cell or a value _NoData_
       for cells not part of the DEM. Water can drain into
       these.

  @post
    1. **elevations** contains the elevations of every cell or a value _NoData_
       for cells not part of the DEM.
    2. **elevations** contains no landscape depressions or digital dams.

  @correctness
    The correctness of this command is determined by inspection. (TODO)
*/
template <Topology topo, class elev_t>
void priority_flood_original(Array2D<elev_t> &elevations){
  GridCellZ_pq<elev_t> open;
  uint64_t processed_cells = 0;
  uint64_t pitc            = 0;
  ProgressBar progress;

  RDLOG_ALG_NAME<<"A Priority-Flood (Original)";
  RDLOG_CITATION<<"Barnes, R., Lehman, C., Mulla, D., 2014. Priority-flood: An optimal depression-filling and watershed-labeling algorithm for digital elevation models. Computers & Geosciences 62, 117–127. doi:10.1016/j.cageo.2013.04.024";
  RDLOG_PROGRESS<<"Setting up boolean flood array matrix...";
  RDLOG_CONFIG  <<"topology = "<<topology_name(topo);

  static_assert(topo==Topology::D8 || topo==Topology::D4);
  constexpr auto dx = get_dx_for_topology<topo>();
  constexpr auto dy = get_dy_for_topology<topo>();
  constexpr auto nmax = get_nmax_for_topology<topo>();

  Array2D<int8_t> closed(elevations.width(),elevations.height(),false);

  RDLOG_MEM_USE<<"The priority queue will require approximately "
           <<(elevations.width()*2+elevations.height()*2)*((long)sizeof(GridCellZ<elev_t>))/1024/1024
               <<"MB of RAM.";

  RDLOG_PROGRESS<<"Adding perimeter cells to the priority queue...";
  seed_priority_flood<topo>(elevations, closed, [&](const int x, const int y){ open.emplace(x,y,elevations(x,y)); });

  RDLOG_PROGRESS<<"Performing the original Priority Flood...";
  progress.start( elevations.size() );
  while(open.size()>0){
    GridCellZ<elev_t> c=open.top();
    open.pop();
    processed_cells++;

    for(int n=1;n<=nmax;n++){
      int nx = c.x+dx[n];
      int ny = c.y+dy[n];
      if(!elevations.in_grid(nx,ny)){
        continue;
      }
      if(closed(nx,ny)){
        continue;
      }

      closed(nx,ny) = true;
      if(elevations(nx,ny)<elevations(c.x,c.y)){
        ++pitc;
      }
      elevations(nx,ny) = std::max(elevations(nx,ny),elevations(c.x,c.y));
      open.emplace(nx,ny,elevations(nx,ny));
    }
    progress.update(processed_cells);
  }
  RDLOG_TIME_USE<<"Succeeded in    = "<<progress.stop() <<" s";
  RDLOG_MISC    <<"Cells processed = "<<processed_cells;
  RDLOG_MISC    <<"Cells in pits   = "<<pitc;
}



/**
  @brief  Fills all pits and removes all digital dams from a DEM, but faster
  @author Richard Barnes (rbarnes@umn.edu)

    Priority-Flood starts on the edges of the DEM and then works its way
    inwards using a priority queue to determine the lowest cell which has
    a path to the edge. The neighbours of this cell are added to the priority
    queue if they are higher. If they are lower, they are raised to the
    elevation of the cell adding them, thereby filling in pits. The neighbors
    are then added to a "pit" queue which is used to flood pits. Cells which
    are higher than a pit being filled are added to the priority queue. In this
    way, pits are filled without incurring the expense of the priority queue.

  @param[in,out]  &elevations   A grid of cell elevations

  @pre
    1. **elevations** contains the elevations of every cell or a value _NoData_
       for cells not part of the DEM. Water can drain into
       these.

  @post
    1. **elevations** contains the elevations of every cell or a value _NoData_
       for cells not part of the DEM.
    2. **elevations** contains no landscape depressions or digital dams.

  @correctness
    The correctness of this command is determined by inspection. (TODO)
*/
template <Topology topo, class elev_t>
void priority_flood_barnes2014(Array2D<elev_t> &elevations){
  GridCellZ_pq<elev_t> open;
  std::queue<GridCellZ<elev_t> > pit;
  uint64_t processed_cells = 0;
  uint64_t pitc            = 0;
  ProgressBar progress;

  RDLOG_ALG_NAME << "Priority-Flood (Improved)";
  RDLOG_CITATION << "Barnes, R., Lehman, C., Mulla, D., 2014. Priority-flood: An optimal depression-filling and watershed-labeling algorithm for digital elevation models. Computers & Geosciences 62, 117–127. doi:10.1016/j.cageo.2013.04.024";
  RDLOG_CONFIG   <<"topology = "<<topology_name(topo);

  static_assert(topo==Topology::D8 || topo==Topology::D4);
  constexpr auto dx = get_dx_for_topology<topo>();
  constexpr auto dy = get_dy_for_topology<topo>();
  constexpr auto nmax = get_nmax_for_topology<topo>();

  RDLOG_PROGRESS << "Setting up boolean flood array matrix...";
  Array2D<int8_t> closed(elevations.width(),elevations.height(),false);

  RDLOG_MEM_USE<<"Priority queue requires approx = "
           <<(elevations.width()*2+elevations.height()*2)*((long)sizeof(GridCellZ<elev_t>))/1024/1024
               <<"MB of RAM.";

  RDLOG_PROGRESS<<"Adding cells to the priority queue...";

  seed_priority_flood<topo>(elevations, closed, [&](const int x, const int y){ open.emplace(x,y,elevations(x,y)); });

  RDLOG_PROGRESS<<"Performing the improved Priority-Flood...";
  progress.start( elevations.size() );
  while(open.size()>0 || pit.size()>0){
    GridCellZ<elev_t> c;
    if(pit.size()>0){
      c=pit.front();
      pit.pop();
    } else {
      c=open.top();
      open.pop();
    }
    processed_cells++;

    for(int n=1;n<=nmax;n++){
      int nx=c.x+dx[n];
      int ny=c.y+dy[n];
      if(!elevations.in_grid(nx,ny)){
        continue;
      }
      if(closed(nx,ny)){
        continue;
      }

      closed(nx,ny)=true;
      if(elevations(nx,ny)<=c.z){
        if(elevations(nx,ny)<c.z){
          ++pitc;
          elevations(nx,ny)=c.z;
        }
        pit.push(GridCellZ<elev_t>(nx,ny,c.z));
      } else {
        open.emplace(nx,ny,elevations(nx,ny));
      }
    }
    progress.update(processed_cells);
  }
  RDLOG_TIME_USE<<"Succeeded in "<<std::fixed<<std::setprecision(1)<<progress.stop()<<" s";
  RDLOG_MISC    <<"Cells processed = "<<processed_cells;
  RDLOG_MISC    <<"Cells in pits = "  <<pitc;
}


/**
  @brief  Modifies floating-point cell elevations to guarantee drainage.
  @author Richard Barnes (rbarnes@umn.edu)

    This version of Priority-Flood starts on the edges of the DEM and then
    works its way inwards using a priority queue to determine the lowest cell
    which has a path to the edge. The neighbours of this cell are added to the
    priority queue if they are higher. If they are lower, then their elevation
    is increased by a small amount to ensure that they have a drainage path and
    they are added to a "pit" queue which is used to flood pits. Cells which
    are higher than a pit being filled are added to the priority queue. In this
    way, pits are filled without incurring the expense of the priority queue.

  @param[in,out]  &elevations   A grid of cell elevations

  @pre
    1. **elevations** contains the elevations of every cell or a value _NoData_
       for cells not part of the DEM. Water can drain into
       these.

  @post
    1. **elevations** contains the elevations of every cell or a value _NoData_
       for cells not part of the DEM.
    2. **elevations** has no landscape depressions, digital dams, or flats.

  @correctness
    The correctness of this command is determined by inspection. (TODO)
*/
template <Topology topo, class elev_t>
void priority_flood_epsilon_barnes2014(Array2D<elev_t> &elevations){
  GridCellZ_pq<elev_t> open;
  std::queue<GridCellZ<elev_t> > pit;
  ProgressBar progress;
  uint64_t processed_cells = 0;
  uint64_t pitc            = 0;
  bool     have_pit_top    = false;    //Whether PitTop is meaningful
  elev_t   PitTop          = elev_t(); //Elevation at which the current pit was entered
  int      false_pit_cells = 0;

  RDLOG_ALG_NAME<<"Priority-Flood+Epsilon";
  RDLOG_CITATION<<"Barnes, R., Lehman, C., Mulla, D., 2014. Priority-flood: An optimal depression-filling and watershed-labeling algorithm for digital elevation models. Computers & Geosciences 62, 117–127. doi:10.1016/j.cageo.2013.04.024";
  RDLOG_CONFIG  <<"topology = "<<topology_name(topo);

  static_assert(topo==Topology::D8 || topo==Topology::D4);
  constexpr auto dx = get_dx_for_topology<topo>();
  constexpr auto dy = get_dy_for_topology<topo>();
  constexpr auto nmax = get_nmax_for_topology<topo>();

  RDLOG_PROGRESS<<"Setting up boolean flood array matrix...";
  Array2D<int8_t> closed(elevations.width(),elevations.height(),false);

  RDLOG_PROGRESS<<"Adding cells to the priority queue...";
  seed_priority_flood<topo>(elevations, closed, [&](const int x, const int y){ open.emplace(x,y,elevations(x,y)); });

  RDLOG_PROGRESS<<"Performing Priority-Flood+Epsilon...";
  progress.start( elevations.size() );
  while(open.size()>0 || pit.size()>0){
    GridCellZ<elev_t> c;
    if(pit.size()>0 && open.size()>0 && open.top().z==pit.front().z){
      c=open.top();
      open.pop();
      have_pit_top=false;
    } else if(pit.size()>0){
      c=pit.front();
      pit.pop();
      if(!have_pit_top){
        PitTop=elevations(c.x,c.y);
        have_pit_top=true;
      }
    } else {
      c=open.top();
      open.pop();
      have_pit_top=false;
    }
    processed_cells++;

    //Neighbours which aren't higher than this are raised to it
    const elev_t raised = std::nextafter(c.z,std::numeric_limits<elev_t>::infinity());

    for(int n=1;n<=nmax;n++){
      int nx=c.x+dx[n];
      int ny=c.y+dy[n];

      if(!elevations.in_grid(nx,ny)){
        continue;
      }

      if(closed(nx,ny)){
        continue;
      }
      closed(nx,ny)=true;

      if(elevations(nx,ny)<=raised){
        if(std::isinf(raised)){
          throw std::invalid_argument("Elevations are too high to fill depressions with an epsilon gradient!");
        }
        if(have_pit_top && PitTop<elevations(nx,ny) && raised>=elevations(nx,ny)){
          ++false_pit_cells;
        }
        ++pitc;
        elevations(nx,ny)=raised;
        pit.emplace(nx,ny,elevations(nx,ny));
      } else {
        open.emplace(nx,ny,elevations(nx,ny));
      }
    }
    progress.update(processed_cells);
  }
  RDLOG_TIME_USE<<"succeeded in "<<progress.stop()<<" s";
  RDLOG_MISC<<"Cells processed = "<<processed_cells;
  RDLOG_MISC<<"Cells in pits = "  <<pitc           ;
  if(false_pit_cells){
    RDLOG_WARN<<"\033[91mW In assigning negligible gradients to depressions, some depressions rose above the surrounding cells. This implies that a larger storage type should be used. The problem occured for "<<false_pit_cells<<" of "<<elevations.num_data_cells()<<".\033[39m";
  }
}


///Priority-Flood+Epsilon is not available for integer data types
template<Topology topo>
void priority_flood_epsilon_barnes2014(Array2D<uint8_t>& /*elevations*/){
  throw std::runtime_error("Priority-Flood+Epsilon is only available for floating-point data types!");
}

///Priority-Flood+Epsilon is not available for integer data types
template<Topology topo>
void priority_flood_epsilon_barnes2014(Array2D<uint16_t>& /*elevations*/){
  throw std::runtime_error("Priority-Flood+Epsilon is only available for floating-point data types!");
}

///Priority-Flood+Epsilon is not available for integer data types
template<Topology topo>
void priority_flood_epsilon_barnes2014(Array2D<int16_t>& /*elevations*/){
  throw std::runtime_error("Priority-Flood+Epsilon is only available for floating-point data types!");
}

///Priority-Flood+Epsilon is not available for integer data types
template<Topology topo>
void priority_flood_epsilon_barnes2014(Array2D<uint32_t>& /*elevations*/){
  throw std::runtime_error("Priority-Flood+Epsilon is only available for floating-point data types!");
}

///Priority-Flood+Epsilon is not available for integer data types
template<Topology topo>
void priority_flood_epsilon_barnes2014(Array2D<int32_t>& /*elevations*/){
  throw std::runtime_error("Priority-Flood+Epsilon is only available for floating-point data types!");
}


/**
  @brief  Route water out of depressions along the lowest path, without filling them
  @author Richard Barnes (rbarnes@umn.edu)

    Priority-Flood starts from the cells from which water can leave the DEM and works
    its way inwards using a priority queue. Each cell drains to the cell from which it
    was reached. The highest elevation on a cell's path out of the DEM is the lowest
    possible: it's the level to which the cell would've been raised by filling
    depressions.

    This combines the flow directions of Metz et al. (2011) with the watershed labels
    of Barnes et al. (2014).

  @param[in]  &elevations  A grid of cell elevations
  @param[in]  leaves       Called as `leaves(x,y)` for each cell from which water leaves
                           the DEM: those on its edge and those next to NoData
  @param[in]  drains       Called as `drains(x,y,n)` for every other cell. The cell's
                           nth neighbour, to which it drains, has already been passed
                           to one of these functions.
*/
template <class elev_t, class L, class D>
void priority_flood_least_cost(const Array2D<elev_t> &elevations, const L leaves, const D drains){
  GridCellZk_low_pq<elev_t> open;
  uint64_t processed_cells = 0;
  ProgressBar progress;

  RDLOG_ALG_NAME<<"Priority-Flood (Least Cost)";
  RDLOG_CITATION<<"Metz, M., Mitasova, H., Harmon, R.S., 2011. Efficient extraction of drainage networks from massive, radar-based elevation models with least cost path search. Hydrology and Earth System Sciences 15, 667–678. doi:10.5194/hess-15-667-2011";
  RDLOG_CITATION<<"Barnes, R., Lehman, C., Mulla, D., 2014. Priority-flood: An optimal depression-filling and watershed-labeling algorithm for digital elevation models. Computers & Geosciences 62, 117–127. doi:10.1016/j.cageo.2013.04.024";

  Array2D<int8_t> closed(elevations.width(),elevations.height(),false);

  seed_priority_flood<Topology::D8>(elevations, closed, [&](const int x, const int y){
    open.emplace(x,y,elevations(x,y));
    leaves(x,y);
  });

  progress.start( elevations.size() );
  while(!open.empty()){
    const auto c = open.top();
    open.pop();
    processed_cells++;

    //Cardinal neighbours come first since they're closer
    for(const int n: {1,3,5,7,2,4,6,8}){
      const int nx = c.x+d8x[n];
      const int ny = c.y+d8y[n];
      if(!elevations.in_grid(nx,ny) || closed(nx,ny)){
        continue;
      }
      closed(nx,ny) = true;
      drains(nx,ny,d8_inverse[n]);
      open.emplace(nx,ny,elevations(nx,ny));
    }
    progress.update(processed_cells);
  }
  RDLOG_TIME_USE<<"succeeded in "<<progress.stop()<<" s";
  RDLOG_MISC<<"Cells processed = "<<processed_cells;
}



/**
  @brief  Fill depressions, but only if they're small
  @author Richard Barnes (rbarnes@umn.edu)

    This is a Priority-Flood. Whenever it reaches a cell which is lower than the cell
    which reached it, it has found a depression. The whole depression is explored
    immediately and is raised to the level of its outlet if it's small enough.

    A depression is a connected set of cells which are lower than the level at which
    water escapes from them. Depressions may share an outlet, but they're measured
    separately. Depressions nested within one which is too large aren't filled.

  @param[in,out]  &elevations   A grid of cell elevations
  @param[in]      max_dep_size  Depression must have <=max_dep_size cells to be
                                filled

  @pre
    1. **elevations** contains the elevations of every cell or a value _NoData_
       for cells not part of the DEM. Water can drain into
       these.

  @post
    1. **elevations** contains the elevations of every cell or a value _NoData_
       for cells not part of the DEM.
    2. **elevations** all landscape depressions <=max_dep_size are filled.

  @correctness
    The correctness of this command is determined by inspection. (TODO)
*/
template <Topology topo, class elev_t>
void priority_flood_barnes2014_max_dep(
  Array2D<elev_t> &elevations,
  uint64_t max_dep_size
){
  GridCellZ_pq<elev_t> open;
  uint64_t processed_cells = 0;
  uint64_t pitc            = 0;
  ProgressBar progress;

  RDLOG_ALG_NAME<<"\nPriority-Flood (Improved) Limited to Maximum Depression Area";
  RDLOG_CITATION<<"Barnes, R., Lehman, C., Mulla, D., 2014. Priority-flood: An optimal depression-filling and watershed-labeling algorithm for digital elevation models. Computers & Geosciences 62, 117–127. doi:10.1016/j.cageo.2013.04.024";
  RDLOG_CONFIG  <<"topology = "<<topology_name(topo);

  static_assert(topo==Topology::D8 || topo==Topology::D4);
  constexpr auto dx = get_dx_for_topology<topo>();
  constexpr auto dy = get_dy_for_topology<topo>();
  constexpr auto nmax = get_nmax_for_topology<topo>();

  RDLOG_PROGRESS<<"Setting up boolean flood array matrix...";
  Array2D<int8_t> closed(elevations.width(),elevations.height(),false);

  RDLOG_MEM_USE<<"The priority queue will require approximately "
           <<(elevations.width()*2+elevations.height()*2)*((long)sizeof(GridCellZ<elev_t>))/1024/1024
               <<"MB of RAM.";

  RDLOG_PROGRESS<<"Adding cells to the priority queue...";

  seed_priority_flood<topo>(elevations, closed, [&](const int x, const int y){ open.emplace(x,y,elevations(x,y)); });

  std::vector<GridCell> depression; //Cells of the depression we're exploring

  //Calls func(nx,ny) for each neighbour which hasn't been reached before
  const auto for_new_neighbours = [&](const int x, const int y, const auto func){
    for(int n=1;n<=nmax;n++){
      const int nx = x+dx[n];
      const int ny = y+dy[n];
      if(elevations.in_grid(nx,ny) && !closed(nx,ny)){
        closed(nx,ny) = true;
        func(nx,ny);
      }
    }
  };

  RDLOG_PROGRESS<<"Performing the improved Priority-Flood...";
  progress.start( elevations.size() );
  while(!open.empty()){
    const auto c = open.top();
    open.pop();
    processed_cells++;

    for_new_neighbours(c.x, c.y, [&](const int nx, const int ny){
      if(!(elevations(nx,ny)<c.z)){
        open.emplace(nx,ny,elevations(nx,ny));
        return;
      }

      //We've found a depression whose outlet is `c`. Explore all of it before looking at
      //the outlet's other neighbours, since they may belong to other depressions.
      depression.clear();
      depression.emplace_back(nx,ny);
      for(size_t i=0;i<depression.size();i++){
        const auto d = depression[i]; //A copy, since the vector may be reallocated
        for_new_neighbours(d.x, d.y, [&](const int ax, const int ay){
          if(elevations(ax,ay)<c.z){
            depression.emplace_back(ax,ay);
          } else {
            open.emplace(ax,ay,elevations(ax,ay));
          }
        });
      }

      if(depression.size()<=max_dep_size){
        for(const auto &d: depression)
          elevations(d.x,d.y) = c.z;
      }
      processed_cells += depression.size();
      pitc            += depression.size();
    });
    progress.update(processed_cells);
  }
  RDLOG_TIME_USE<<"Succeeded in "<<std::fixed<<std::setprecision(1)<<progress.stop()<<" s";
  RDLOG_MISC<<"Cells processed = "<<processed_cells;
  RDLOG_MISC<<"Cells in pits = "  <<pitc;
}

}
