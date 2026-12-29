#pragma once

#include <richdem/common/constants.hpp>
#include <richdem/common/logger.hpp>
#include <richdem/common/array2d.hpp>
#include <richdem/flowmet/apportion.hpp>

#include <cmath>
#include <numbers>

namespace richdem {

template<class elev_t>
void fm_dinfinity(
  const Array2D<elev_t> &elevations,
  float *const props
){
  RDLOG_ALG_NAME<<"Tarboton (1997) Flow Accumulation (aka D-Infinity, D∞)";
  RDLOG_CITATION<<"Tarboton, D.G., 1997. A new method for the determination of flow directions and upslope areas in grid digital elevation models. Water resources research 33, 309–319.";

  //TODO: Assumes that the width and height of grid cells are equal and scaled
  //to 1.
  constexpr double d1   = 1;
  constexpr double d2   = 1;
  const     float  dang = std::atan2(d2,d1);

  const auto nwrap = [](int8_t n){ return (n==9)?1:n; };

  //Table 1 of Tarboton (1997)
  //          Column #  =   0    1    2    3    4    5   6    7
  // const int    dy_e1[8] = { 0 , -1 , -1 ,  0 ,  0 ,  1 , 1 ,  0 };
  // const int    dx_e1[8] = { 1 ,  0 ,  0 , -1 , -1 ,  0 , 0 ,  1 };
  // const int    dy_e2[8] = {-1 , -1 , -1 , -1 ,  1 ,  1 , 1 ,  1 };
  // const int    dx_e2[8] = { 1 ,  1 , -1 , -1 , -1 , -1 , 1 ,  1 };
  // const double ac[8]    = { 0.,  1.,  1.,  2.,  2.,  3., 3.,  4.};
  // const double af[8]    = { 1., -1.,  1., -1.,  1., -1., 1., -1.};

  //I remapped the foregoing table for ease of use with RichDEM. The facets
  //are renumbered as follows:
  //    3->1    2->2    1->3    0->4    7->5    6->6    5->7    4->8
  //This gives the following table
  //  Remapped Facet #  =  -   1    2     3    4    5   6    7    8
  //  Tarboton Facet #  =  -   3    2     1    0    7   6    5    4
  const int    dy_e1[9] = {0,  0 , -1 ,  -1 ,  0 ,  0 , 1 ,  1 ,  0  };
  const int    dx_e1[9] = {0, -1 ,  0 ,   0 ,  1 ,  1 , 0 ,  0 , -1  };
  const int    dy_e2[9] = {0, -1 , -1 ,  -1 , -1 ,  1 , 1 ,  1 ,  1  };
  const int    dx_e2[9] = {0, -1 , -1 ,   1 ,  1 ,  1 , 1 , -1 , -1  };
  //const double ac[9]    = {0,  2.,  1.,   1.,  0.,  4., 3.,  3.,  2. };
  const double af[9]    = {0, -1.,  1.,  -1.,  1., -1., 1., -1.,  1. };

  detail::apportion_cells<Topology::D8>(elevations, props, [&](const int x, const int y, float *const p){
    int8_t nmax = -1;
    double smax = 0;
    float  rmax = 0;

    for(int n=1;n<=8;n++){
      //Choose elevations based on Table 1 of Tarboton (1997)
      const elev_t e0 = elevations(x,y);
      const elev_t e1 = elevations(x+dx_e1[n],y+dy_e1[n]);
      const elev_t e2 = elevations(x+dx_e2[n],y+dy_e2[n]);

      const double s1 = elevation_difference(e0,e1)/d1;
      const double s2 = elevation_difference(e1,e2)/d2;

      double r = std::atan2(s2,s1);
      double s;

      if(r<1e-7){
        r = 0;
        s = s1;
      } else if(r>dang-1e-7){
        r = dang;
        s = elevation_difference(e0,e2)/sqrt(d1*d1+d2*d2);
      } else {
        s = sqrt(s1*s1+s2*s2);
      }

      if(s>smax){
        smax = s;
        nmax = n;
        rmax = r;
      }
    }

    if(nmax==-1){
      return false;
    }

    //Each facet lies between a cardinal neighbour (e1) and a diagonal one (e2).
    //rmax is the angle of flow from the cardinal towards the diagonal. The closer
    //the flow is to a neighbour, the more of it that neighbour receives.
    const int cardinal = (af[nmax]==-1) ? nmax : nwrap(nmax+1);
    const int diagonal = (af[nmax]==-1) ? nwrap(nmax+1) : nmax;

    if(rmax==0){
      p[cardinal] = 1;
    } else if(rmax==dang){
      p[diagonal] = 1;
    } else {
      p[cardinal] = 1-rmax/(std::numbers::pi/4.);
      p[diagonal] = rmax/(std::numbers::pi/4.);
    }
    return true;
  });
}

}
