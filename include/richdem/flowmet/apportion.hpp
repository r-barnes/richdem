/**
  @file
  @brief What the flow metrics have in common

  Flow metrics write to a flat array of `9*width*height` values, 9 for each cell.
  The first is `HAS_FLOW_GEN`, `NO_FLOW_GEN`, or `NO_DATA_GEN`. The remainder are
  the proportions of the cell's flow which go to neighbours 1-8. Values which
  aren't positive indicate no flow.
*/
#pragma once

#include <richdem/common/array2d.hpp>
#include <richdem/common/constants.hpp>
#include <richdem/common/progress_bar.hpp>
#include <richdem/flowmet/elevation_drop.hpp>
#include <richdem/flowmet/steepest_neighbour.hpp>

#include <algorithm>
#include <cstddef>

namespace richdem::detail {

/**
  @brief Apportion the flow of every cell

  This deals with the cells which are the same for every flow metric: NoData
  cells, those which drain into NoData, and those on the edge of the grid, which
  don't direct flow anywhere.

  @param[in]  elevations An elevation field
  @param[out] props      Array of `9*elevations.size()` values
  @param[in]  apportion  `apportion(x, y, p)` sets the proportions `p[1]` to `p[8]`
                         of one of the other cells and returns whether it produced
                         any flow. All of its neighbours have data. The proportions
                         begin as NO_FLOW_GEN.
*/
template<Topology topo, class E, class F>
void apportion_cells(const Array2D<E> &elevations, float *const props, const F apportion){
  ProgressBar progress;
  progress.start(elevations.size());

  #pragma omp parallel for collapse(2)
  for(int y=0;y<elevations.height();y++)
  for(int x=0;x<elevations.width();x++){
    ++progress;

    float *const p = props+9*static_cast<std::size_t>(elevations.xy_to_i(x,y));
    std::fill(p, p+9, NO_FLOW_GEN);

    if(elevations.is_no_data(x,y)){
      p[0] = NO_DATA_GEN;
      continue;
    }

    if(elevations.is_edge_cell(x,y)){
      continue;
    }

    const int n = no_data_neighbour<topo>(elevations, x, y);
    if(n!=NO_FLOW){
      p[0] = HAS_FLOW_GEN;
      p[topo==Topology::D4 ? d4_to_d8[n] : n] = 1;
    } else if(apportion(x, y, p)){
      p[0] = HAS_FLOW_GEN;
    }
  }
  progress.stop();
}

/**
  @brief Divide each cell's flow among all of its lower neighbours

  @param[in]  elevations An elevation field
  @param[out] props      Proportion of flow each neighbour receives
  @param[in]  share      `share(slope, n)` is the relative amount of flow which
                         neighbour `n` receives. Slopes are divided by the cell's
                         steepest slope, so they're in (0,1]. This prevents the
                         powers of gentle slopes from underflowing, which would
                         stop the flow. It doesn't affect the proportions if
                         `share` is a power of the slope times a constant.
*/
template<class E, class F>
void apportion_downslope(const Array2D<E> &elevations, float *const props, const F share){
  apportion_cells<Topology::D8>(elevations, props, [&](const int x, const int y, float *const p){
    const E e = elevations(x,y);

    double slope[9] = {0,0,0,0,0,0,0,0,0};
    double steepest = 0;

    for(int n=1;n<=8;n++){
      const E ne = elevations(x+d8x[n],y+d8y[n]);
      if(ne<e){
        slope[n] = elevation_drop(e,ne)/d8r[n];
        steepest = std::max(steepest, slope[n]);
      }
    }

    if(steepest==0){
      return false;
    }

    double total = 0;
    for(int n=1;n<=8;n++){
      if(slope[n]>0){
        slope[n] = share(slope[n]/steepest, n);
        total   += slope[n];
      }
    }

    for(int n=1;n<=8;n++)
      p[n] = slope[n]/total;
    return true;
  });
}

}
