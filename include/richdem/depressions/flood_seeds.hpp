#pragma once

#include <richdem/common/Array2D.hpp>
#include <richdem/common/constants.hpp>

namespace richdem {

/**
  @brief Find the cells from which a Priority-Flood should begin

  These are the cells from which water can leave the DEM: those on the edge of the
  grid and those next to a NoData cell. NoData cells are marked as closed so that
  the flood never enters them. Accordingly, the value of NoData is irrelevant.

  @param[in]     dem     Elevations
  @param[in,out] closed  Should be zero everywhere. Seeds and NoData cells are set
                         to `closed_value`.
  @param[in]     add     Function which is called as `add(x, y)` once for each seed
*/
template<Topology topo, class T, class C, class F>
void seed_priority_flood(const Array2D<T> &dem, Array2D<C> &closed, F add, const C closed_value = 1){
  constexpr auto dx   = get_dx_for_topology<topo>();
  constexpr auto dy   = get_dy_for_topology<topo>();
  constexpr auto nmax = get_nmax_for_topology<topo>();

  const auto seed = [&](const int x, const int y){
    if(closed(x,y) || dem.is_no_data(x,y)){
      return;
    }
    closed(x,y) = closed_value;
    add(x,y);
  };

  for(int x=0;x<dem.width();x++){
    seed(x,0);
    seed(x,dem.height()-1);
  }
  for(int y=0;y<dem.height();y++){
    seed(0,y);
    seed(dem.width()-1,y);
  }

  if(!dem.has_no_data()){
    return;
  }

  for(int y=0;y<dem.height();y++)
  for(int x=0;x<dem.width();x++){
    if(!dem.is_no_data(x,y)){
      continue;
    }
    closed(x,y) = closed_value;
    for(int n=1;n<=nmax;n++)
      if(dem.in_grid(x+dx[n],y+dy[n])){
        seed(x+dx[n],y+dy[n]);
      }
  }
}

}
