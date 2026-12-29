#pragma once

#include <richdem/common/logger.hpp>
#include <richdem/common/array2d.hpp>
#include <richdem/common/array3d.hpp>
#include <richdem/flowmet/downslope.hpp>

namespace richdem {

///Neighbours receive flow in proportion to `contour_length*slope`
template<class E>
void fm_quinn(const Array2D<E> &elevations, Array3D<float> &props){
  RDLOG_ALG_NAME<<"Quinn (1991) Flow Accumulation (aka MFD, MD8)";
  RDLOG_CITATION<<"Quinn, P., Beven, K., Chevallier, P., Planchon, O., 1991. The Prediction Of Hillslope Flow Paths For Distributed Hydrological Modelling Using Digital Terrain Models. Hydrological Processes 5, 59–79.";

  //Effective contour lengths, relative to the width of a cell
  constexpr double cardinal = 0.5;
  constexpr double diagonal = SQRT2/4;
  detail::apportion_downslope(elevations, props, [=](const double slope, const int n){
    return slope*(n8_diag[n] ? diagonal : cardinal);
  });
}

}
