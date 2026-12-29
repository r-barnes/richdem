#pragma once

#include <richdem/common/array2d.hpp>
#include <richdem/common/constants.hpp>
#include <richdem/common/logger.hpp>
#include <richdem/flowmet/apportion.hpp>
#include <richdem/flowmet/steepest_neighbour.hpp>

namespace richdem {

namespace detail {

//TODO: Add Marks et al (1984)
template<Topology topo, class E>
void fm_ocallaghan(const Array2D<E> &elevations, float *const props){
  RDLOG_ALG_NAME<<"O'Callaghan (1984)/Marks (1984) D8/D4 Flow Accumulation";
  RDLOG_CITATION<<"O'Callaghan, J.F., Mark, D.M., 1984. The Extraction of Drainage Networks from Digital Elevation Data. Computer vision, graphics, and image processing 28, 323--344.";
  RDLOG_CONFIG  <<"topology = "<<topology_name(topo);

  apportion_cells<topo>(elevations, props, [&](const int x, const int y, float *const p){
    const int n = steepest_neighbour<topo>(elevations, x, y);
    if(n==NO_FLOW){
      return false;
    }
    p[topo==Topology::D4 ? d4_to_d8[n] : n] = 1;
    return true;
  });
}

}

///All flow goes to the steepest of 8 neighbours
template<class E>
void fm_d8(const Array2D<E> &elevations, float *const props){
  detail::fm_ocallaghan<Topology::D8>(elevations, props);
}

///All flow goes to the steepest of 4 neighbours
template<class E>
void fm_d4(const Array2D<E> &elevations, float *const props){
  detail::fm_ocallaghan<Topology::D4>(elevations, props);
}

}
