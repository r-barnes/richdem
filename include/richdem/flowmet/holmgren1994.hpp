#pragma once

#include <richdem/common/logger.hpp>
#include <richdem/common/array2d.hpp>
#include <richdem/common/array3d.hpp>
#include <richdem/flowmet/downslope.hpp>

#include <cmath>

namespace richdem {

///Neighbours receive flow in proportion to `slope^x`
template<class E>
void fm_holmgren(const Array2D<E> &elevations, Array3D<float> &props, const double x){
  RDLOG_ALG_NAME<<"Holmgren (1994) Flow Accumulation (aka MFD, MD8)";
  RDLOG_CITATION<<"Holmgren, P., 1994. Multiple flow direction algorithms for runoff modelling in grid based elevation models: an empirical evaluation. Hydrological processes 8, 327–334.";
  RDLOG_CONFIG<<"x = "<<x;
  detail::apportion_downslope(elevations, props, [&](const double slope, int){ return std::pow(slope, x); });
}

}
