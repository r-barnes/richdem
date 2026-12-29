#pragma once

#include <richdem/common/constants.hpp>
#include <richdem/depressions/barnes2014.hpp>
#include <richdem/depressions/lindsay2016.hpp>
#include <richdem/depressions/wei2018.hpp>
#include <richdem/depressions/zhou2016.hpp>
#include <stdexcept>

namespace richdem {

template<Topology topo, class T>
void fill_depressions_in_place(Array2D<T> &dem){
  if(topo==Topology::D8){
    priority_flood_zhou2016(dem);
  } else if(topo==Topology::D4){
    priority_flood_barnes2014<Topology::D4>(dem);
  } else {
    throw std::runtime_error("Unknown topology!");
  }
}

template<Topology topo, class T> void fill_depressions_epsilon_in_place(Array2D<T> &dem){ priority_flood_epsilon_barnes2014<topo>(dem); }
template<Topology topo, class T> void breach_depressions_in_place     (Array2D<T> &dem, const double gradient = 0){ complete_breaching_lindsay2016<topo>(dem, gradient); }

}
