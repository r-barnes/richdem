/**
  @file
  @brief Choosing the neighbour to which a cell drains

  Everything which directs flow uses these, so that they agree.
*/
#pragma once

#include <richdem/common/array2d.hpp>
#include <richdem/common/constants.hpp>
#include <richdem/flowmet/elevation_drop.hpp>

#include <cassert>

namespace richdem {

/**
  @brief Find a neighbour which is NoData

  Water drains into NoData, so such a neighbour takes all of a cell's flow no
  matter which flow metric is used.

  @param[in] elevations An elevation field
  @param[in] x          x coordinate of a cell which isn't on the edge of the grid
  @param[in] y          y coordinate of the cell

  @return Direction of the neighbour in the topology, or NO_FLOW if there isn't one
*/
template<Topology topo, class T>
int no_data_neighbour(const Array2D<T> &elevations, const int x, const int y){
  constexpr auto dx   = get_dx_for_topology<topo>();
  constexpr auto dy   = get_dy_for_topology<topo>();
  constexpr auto nmax = get_nmax_for_topology<topo>();
  assert(!elevations.is_edge_cell(x,y));

  //Cardinal neighbours come first since they're closer
  constexpr int step = (topo==Topology::D8) ? 2 : 1;
  for(int start=1;start<=step;start++)
  for(int n=start;n<=nmax;n+=step)
    if(elevations.is_no_data(x+dx[n],y+dy[n])){
      return n;
    }
  return NO_FLOW;
}

/**
  @brief Find the neighbour with the steepest downwards slope

  @param[in] elevations An elevation field
  @param[in] x          x coordinate of a cell which isn't on the edge of the grid
                        and has no NoData neighbours
  @param[in] y          y coordinate of the cell

  @return Direction of the neighbour in the topology, or NO_FLOW if none are lower
*/
template<Topology topo, class T>
int steepest_neighbour(const Array2D<T> &elevations, const int x, const int y){
  constexpr auto dx   = get_dx_for_topology<topo>();
  constexpr auto dy   = get_dy_for_topology<topo>();
  constexpr auto nmax = get_nmax_for_topology<topo>();
  assert(!elevations.is_edge_cell(x,y));

  const T e = elevations(x,y);

  int    steepest_n     = NO_FLOW;
  double steepest_slope = 0;
  for(int n=1;n<=nmax;n++){
    const T ne = elevations(x+dx[n],y+dy[n]);
    if(!(ne<e)){
      continue;
    }
    //Diagonal neighbours are farther away, so the steepest neighbour isn't
    //always the lowest
    const double distance = (topo==Topology::D8) ? d8r[n] : 1;
    const double slope    = elevation_drop(e,ne)/distance;
    if(steepest_n==NO_FLOW || slope>steepest_slope){
      steepest_n     = n;
      steepest_slope = slope;
    }
  }
  return steepest_n;
}

}
