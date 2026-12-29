#pragma once

#include <richdem/common/constants.hpp>
#include <richdem/common/logger.hpp>
#include <richdem/common/array2d.hpp>
#include <richdem/common/array3d.hpp>
#include <richdem/common/progress_bar.hpp>
#include <richdem/flowmet/elevation_drop.hpp>

namespace richdem {

namespace detail {

//TODO: Add Marks et al (1984)
template <Topology topo, class elev_t>
void fm_ocallaghan(
  const Array2D<elev_t> &elevations,
  Array3D<float> &props
){
  RDLOG_ALG_NAME<<"O'Callaghan (1984)/Marks (1984) D8/D4 Flow Accumulation";
  RDLOG_CITATION<<"O'Callaghan, J.F., Mark, D.M., 1984. The Extraction of Drainage Networks from Digital Elevation Data. Computer vision, graphics, and image processing 28, 323--344.";
  RDLOG_CONFIG  <<"topology = "<<topology_name(topo);

  constexpr auto dx = get_dx_for_topology<topo>();
  constexpr auto dy = get_dy_for_topology<topo>();
  const double *const distance = topo==Topology::D8 ? d8r : d4r.data();
  constexpr auto nmax = get_nmax_for_topology<topo>();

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

    const auto ci = elevations.xy_to_i(x, y);
    const auto ce = elevations(ci);

    int    steepest_n     = 0;
    double steepest_slope = 0;
    for(int n=1;n<=nmax;n++){
      const int nx = x + dx[n];
      const int ny = y + dy[n];

      if(elevations.is_no_data(nx, ny)){ //TODO: Don't I want water to drain this way?
        continue;
      }

      const elev_t ne = elevations(nx, ny);

      if(ne>=ce){
        continue;
      }

      //Diagonal neighbours are farther away, so the steepest neighbour isn't
      //always the lowest
      const double slope = elevation_drop(ce,ne)/distance[n];
      if(steepest_n==0 || slope>steepest_slope){
        steepest_slope = slope;
        steepest_n     = n;
      }
    }

    if(steepest_n==0){
      continue;
    }

    props(x,y,0) = HAS_FLOW_GEN;

    assert(ce>=elevations(x+dx[steepest_n],y+dy[steepest_n])); //Ensure flow goes downhill

    props(x,y,topo==Topology::D4 ? d4_to_d8[steepest_n] : steepest_n) = 1;
  }
  progress.stop();
}

}



template<class elev_t>
void fm_d8(const Array2D<elev_t> &elevations, Array3D<float> &props){
  detail::fm_ocallaghan<Topology::D8>(elevations, props);
}



template<class elev_t>
void fm_d4(const Array2D<elev_t> &elevations, Array3D<float> &props){
  detail::fm_ocallaghan<Topology::D4>(elevations, props);
}

}
