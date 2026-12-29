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

#include <vector>

namespace richdem {

// clang-format off
template<class elev_t, class accum_t> void fa_dinfinity          (const Array2D<elev_t> &elevations, Array2D<accum_t> &accum)                { std::vector<float> props(9*elevations.size()); fm_dinfinity                      (elevations, props.data()         );  flow_accumulation_in_place(props.data(), accum); }
template<class elev_t, class accum_t> void fa_holmgren           (const Array2D<elev_t> &elevations, Array2D<accum_t> &accum, double xparam) { std::vector<float> props(9*elevations.size()); fm_holmgren                       (elevations, props.data(), xparam );  flow_accumulation_in_place(props.data(), accum); }
template<class elev_t, class accum_t> void fa_quinn              (const Array2D<elev_t> &elevations, Array2D<accum_t> &accum)                { std::vector<float> props(9*elevations.size()); fm_quinn                          (elevations, props.data()         );  flow_accumulation_in_place(props.data(), accum); }
template<class elev_t, class accum_t> void fa_freeman            (const Array2D<elev_t> &elevations, Array2D<accum_t> &accum, double xparam) { std::vector<float> props(9*elevations.size()); fm_freeman                        (elevations, props.data(), xparam );  flow_accumulation_in_place(props.data(), accum); }
template<class elev_t, class accum_t> void fa_rho8               (const Array2D<elev_t> &elevations, Array2D<accum_t> &accum)                { std::vector<float> props(9*elevations.size()); fm_rho8                           (elevations, props.data()         );  flow_accumulation_in_place(props.data(), accum); }
template<class elev_t, class accum_t> void fa_rho4               (const Array2D<elev_t> &elevations, Array2D<accum_t> &accum)                { std::vector<float> props(9*elevations.size()); fm_rho4                           (elevations, props.data()         );  flow_accumulation_in_place(props.data(), accum); }
template<class elev_t, class accum_t> void fa_d8                 (const Array2D<elev_t> &elevations, Array2D<accum_t> &accum)                { std::vector<float> props(9*elevations.size()); fm_d8                             (elevations, props.data()         );  flow_accumulation_in_place(props.data(), accum); }
template<class elev_t, class accum_t> void fa_d4                 (const Array2D<elev_t> &elevations, Array2D<accum_t> &accum)                { std::vector<float> props(9*elevations.size()); fm_d4                             (elevations, props.data()         );  flow_accumulation_in_place(props.data(), accum); }
// clang-format on

}  // namespace richdem
