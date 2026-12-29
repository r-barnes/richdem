#pragma once

#include <richdem/common/array2d.hpp>
#include <richdem/common/array3d.hpp>
#include <richdem/common/constants.hpp>
#include <richdem/common/progress_bar.hpp>
#include <richdem/flowmet/elevation_drop.hpp>

#include <algorithm>

namespace richdem::detail {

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
void apportion_downslope(const Array2D<E> &elevations, Array3D<float> &props, const F share){
  props.set_all(NO_FLOW_GEN);
  props.set_no_data(NO_DATA_GEN);

  ProgressBar progress;
  progress.start(elevations.size());

  #pragma omp parallel for collapse(2)
  for(int y=0;y<elevations.height();y++)
  for(int x=0;x<elevations.width();x++){
    ++progress;

    if(elevations.is_no_data(x,y)){
      props(x,y,0) = NO_DATA_GEN;
      continue;
    }

    if(elevations.is_edge_cell(x,y)){
      continue;
    }

    const E e = elevations(x,y);

    double slope[9] = {0,0,0,0,0,0,0,0,0};
    double steepest = 0;

    for(int n=1;n<=8;n++){
      const int nx = x+d8x[n];
      const int ny = y+d8y[n];

      if(elevations.is_no_data(nx,ny)){ //TODO: Don't I want water to drain this way?
        continue;
      }

      const E ne = elevations(nx,ny);
      if(ne<e){
        slope[n] = elevation_drop(e,ne)/dr[n];
        steepest = std::max(steepest, slope[n]);
      }
    }

    if(steepest==0){
      continue;
    }

    double total = 0;
    for(int n=1;n<=8;n++){
      if(slope[n]>0){
        slope[n] = share(slope[n]/steepest, n);
        total   += slope[n];
      }
    }

    props(x,y,0) = HAS_FLOW_GEN;
    for(int n=1;n<=8;n++)
      props(x,y,n) = slope[n]/total;
  }
  progress.stop();
}

}
