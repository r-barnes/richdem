#pragma once

#include <richdem/flats/barnes2014.hpp>
#include <richdem/flowmet/d8_flowdirs.hpp>

namespace richdem {

/**
  @brief  Alters the elevations of the DEM so that all flats drain
  @author Richard Barnes (rbarnes@umn.edu)

  This alters elevations within the DEM so that all cells will have a drainage
  path.

  @param[in]     &elevations  An elevations field

  @post
    1. Every cell which is part of a flat that can be drained will have its
       elevation altered in such a way as to guarantee that it does drain.
*/
template<class T>
void resolve_flats_epsilon(
  Array2D<T> &elevations
){
  Array2D<int32_t> flat_mask, labels;
  get_flat_mask(elevations, flat_mask, labels);
  resolve_flats_epsilon_barnes2014(flat_mask, labels, elevations);
}

/**
  @brief  Calculates D8 flow directions such that all flats drain

  This doesn't alter elevations, so it works for all data types.

  @param[in]  &elevations  An elevations field. Fill depressions first.
  @param[out] &flowdirs    D8 flow directions. Cells of flats which can't be drained
                           are marked NO_FLOW.
*/
template<class T, class U>
void resolve_flats_flowdirs(
  const Array2D<T> &elevations,
  Array2D<U>       &flowdirs
){
  Array2D<int32_t> flat_mask, labels;
  d8_flow_directions(elevations, flowdirs);
  get_flat_mask(elevations, flat_mask, labels);
  resolve_flats_flowdirs_barnes2014(flat_mask, labels, flowdirs);
}

}
