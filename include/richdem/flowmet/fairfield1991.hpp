#pragma once

#include <richdem/common/constants.hpp>
#include <richdem/common/logger.hpp>
#include <richdem/common/array2d.hpp>
#include <richdem/common/random.hpp>
#include <richdem/flowmet/apportion.hpp>

namespace richdem {

///Hash a cell's address to a number in [0,1). This makes the random flow metrics
///reproducible regardless of the number of threads used.
inline double fairfield_random(const uint64_t seed, const uint64_t ci, const uint64_t n){
  //SplitMix64
  uint64_t z = seed + 0x9e3779b97f4a7c15ULL*(9*ci+n+1);
  z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
  z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
  z =  z ^ (z >> 31);
  return (z >> 11)*0x1.0p-53;
}

namespace detail {

///@param[in] seed  Results are the same whenever the same seed is used
template <Topology topo, class E>
void fm_fairfield_leymarie(const Array2D<E> &elevations, float *const props, const uint64_t seed){
  RDLOG_ALG_NAME<<"Fairfield (1991) Rho8/Rho4 Flow Accumulation";
  RDLOG_CITATION<<"Fairfield, J., Leymarie, P., 1991. Drainage networks from grid digital elevation models. Water resources research 27, 709–717.";

  constexpr auto dx   = get_dx_for_topology<topo>();
  constexpr auto dy   = get_dy_for_topology<topo>();
  constexpr auto nmax = get_nmax_for_topology<topo>();

  apportion_cells<topo>(elevations, props, [&](const int x, const int y, float *const p){
    const E    e  = elevations(x,y);
    const auto ci = elevations.xy_to_i(x,y);

    int    greatest_n     = NO_FLOW;
    double greatest_slope = 0;
    for(int n=1;n<=nmax;n++){
      const E ne = elevations(x+dx[n],y+dy[n]);
      if(!(ne<e)){
        continue;
      }

      double rho_slope = elevation_drop(e,ne);
      if(topo==Topology::D8 && n8_diag[n]){
        rho_slope *= 1/(2-fairfield_random(seed, ci, n));
      } else if(topo==Topology::D4 && (n==D4_NORTH || n==D4_SOUTH)){
        rho_slope *= 1/(1/fairfield_random(seed, ci, n)-1);
      }

      //rho_slope is zero if the drop is tiny enough to underflow
      if(greatest_n==NO_FLOW || rho_slope>greatest_slope){
        greatest_n     = n;
        greatest_slope = rho_slope;
      }
    }

    if(greatest_n==NO_FLOW){
      return false;
    }
    p[topo==Topology::D4 ? d4_to_d8[greatest_n] : greatest_n] = 1;
    return true;
  });
}

}



template<class E>
void fm_rho8(const Array2D<E> &elevations, float *const props, const uint64_t seed = uniform_bits<uint64_t>()){
  //Algorithm headers are taken care of in fm_fairfield_leymarie()
  detail::fm_fairfield_leymarie<Topology::D8>(elevations, props, seed);
}



template<class E>
void fm_rho4(const Array2D<E> &elevations, float *const props, const uint64_t seed = uniform_bits<uint64_t>()){
  //Algorithm headers are taken care of in fm_fairfield_leymarie()
  detail::fm_fairfield_leymarie<Topology::D4>(elevations, props, seed);
}

}
