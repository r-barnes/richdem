#pragma once

#include <richdem/common/constants.hpp>
#include <richdem/common/logger.hpp>
#include <richdem/common/Array2D.hpp>
#include <richdem/common/Array3D.hpp>
#include <richdem/common/ProgressBar.hpp>

#include <algorithm>
#include <cmath>

namespace richdem {

template<class E>
void FM_Holmgren(
  const Array2D<E> &elevations,
  Array3D<float> &props,
  const double xparam
){
  RDLOG_ALG_NAME<<"Holmgren (1994) Flow Accumulation (aka MFD, MD8)";
  RDLOG_CITATION<<"Holmgren, P., 1994. Multiple flow direction algorithms for runoff modelling in grid based elevation models: an empirical evaluation. Hydrological processes 8, 327–334.";
  RDLOG_CONFIG<<"x = "<<xparam;

  props.setAll(NO_FLOW_GEN);
  props.setNoData(NO_DATA_GEN);

  constexpr double L1   = 0.5;
  constexpr double L2   = 0.354; //TODO: More decimal places
  constexpr double L[9] = {0,L1,L2,L1,L2,L1,L2,L1,L2};

  ProgressBar progress;
  progress.start(elevations.size());

  #pragma omp parallel for collapse(2)
  for(int y=0;y<elevations.height();y++)
  for(int x=0;x<elevations.width();x++){
    ++progress;

    if(elevations.isNoData(x,y)){
      props(x,y,0) = NO_DATA_GEN;
      continue;
    }

    if(elevations.isEdgeCell(x,y))
      continue;

    const E e = elevations(x,y);

    double grad[9]  = {0,0,0,0,0,0,0,0,0};
    double max_grad = 0;

    for(int n=1;n<=8;n++){
      const int nx = x+d8x[n];
      const int ny = y+d8y[n];

      if(!elevations.inGrid(nx,ny))
        continue;
      if(elevations.isNoData(nx,ny)) //TODO: Don't I want water to drain this way?
        continue;

      const E ne = elevations(nx,ny);

      if(ne<e){
        grad[n]  = static_cast<double>(e-ne);
        max_grad = std::max(max_grad, grad[n]);
      }
    }

    if(max_grad==0)
      continue;

    //Dividing by the greatest drop doesn't affect the proportions, but prevents
    //the powers of gentle slopes from underflowing, which would stop the flow
    double C = 0;
    for(int n=1;n<=8;n++){
      if(grad[n]>0){
        grad[n] = std::pow(grad[n]/max_grad/dr[n]*L[n], xparam);
        C      += grad[n];
      }
    }

    props(x,y,0) = HAS_FLOW_GEN;
    for(int n=1;n<=8;n++)
      props(x,y,n) = grad[n]/C;
  }
  progress.stop();
}

}
