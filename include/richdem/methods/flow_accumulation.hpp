#pragma once

#include <richdem/flowmet/fairfield1991.hpp>
#include <richdem/flowmet/freeman1991.hpp>
#include <richdem/flowmet/holmgren1994.hpp>
#include <richdem/flowmet/ocallaghan1984.hpp>
#include <richdem/flowmet/orlandini2003.hpp>
#include <richdem/flowmet/quinn1991.hpp>
#include <richdem/flowmet/seibert2007.hpp>
#include <richdem/flowmet/tarboton1997.hpp>
#include <richdem/methods/flow_accumulation_generic.hpp>

namespace richdem {

// clang-format off
template<class elev_t, class accum_t> void fa_dinfinity          (const Array2D<elev_t> &elevations, Array2D<accum_t> &accum)                { Array3D<float> props(elevations); fm_dinfinity                      (elevations, props         );  flow_accumulation_in_place(props, accum); }
template<class elev_t, class accum_t> void fa_holmgren           (const Array2D<elev_t> &elevations, Array2D<accum_t> &accum, double xparam) { Array3D<float> props(elevations); fm_holmgren                       (elevations, props, xparam );  flow_accumulation_in_place(props, accum); }
template<class elev_t, class accum_t> void fa_quinn              (const Array2D<elev_t> &elevations, Array2D<accum_t> &accum)                { Array3D<float> props(elevations); fm_quinn                          (elevations, props         );  flow_accumulation_in_place(props, accum); }
template<class elev_t, class accum_t> void fa_freeman            (const Array2D<elev_t> &elevations, Array2D<accum_t> &accum, double xparam) { Array3D<float> props(elevations); fm_freeman                        (elevations, props, xparam );  flow_accumulation_in_place(props, accum); }
template<class elev_t, class accum_t> void fa_rho8               (const Array2D<elev_t> &elevations, Array2D<accum_t> &accum)                { Array3D<float> props(elevations); fm_rho8                           (elevations, props         );  flow_accumulation_in_place(props, accum); }
template<class elev_t, class accum_t> void fa_rho4               (const Array2D<elev_t> &elevations, Array2D<accum_t> &accum)                { Array3D<float> props(elevations); fm_rho4                           (elevations, props         );  flow_accumulation_in_place(props, accum); }
template<class elev_t, class accum_t> void fa_d8                 (const Array2D<elev_t> &elevations, Array2D<accum_t> &accum)                { Array3D<float> props(elevations); fm_d8                             (elevations, props         );  flow_accumulation_in_place(props, accum); }
template<class elev_t, class accum_t> void fa_d4                 (const Array2D<elev_t> &elevations, Array2D<accum_t> &accum)                { Array3D<float> props(elevations); fm_d4                             (elevations, props         );  flow_accumulation_in_place(props, accum); }
// clang-format on

}  // namespace richdem
