#pragma once

#include <richdem/common/logger.hpp>
#include <richdem/common/array2d.hpp>
#include <richdem/common/array3d.hpp>
#include <richdem/flowmet/downslope.hpp>

#include <cmath>

namespace richdem {

///Neighbours receive flow in proportion to `slope^p`
template<class E>
void fm_freeman(const Array2D<E> &elevations, Array3D<float> &props, const double p){
  RDLOG_ALG_NAME<<"Freeman (1991) Flow Accumulation (aka MFD, MD8)";
  RDLOG_CITATION<<"Freeman, T.G., 1991. Calculating catchment area with divergent flow based on a regular grid. Computers & Geosciences 17, 413–422.";
  RDLOG_CONFIG<<"p = "<<p;
  detail::apportion_downslope(elevations, props, [&](const double slope, int){ return std::pow(slope, p); });
}

}
