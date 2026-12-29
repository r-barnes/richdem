#pragma once

#include <algorithm>
#include <cmath>
#include <limits>
#include <type_traits>

namespace richdem {

///How far `to` is below `from`. Requires `to<=from`. This is exact for integers
///of any size, for which `from-to` might overflow.
template<class T>
double ElevationDrop(const T from, const T to){
  if constexpr(std::is_integral_v<T>){
    using U = std::make_unsigned_t<T>;
    return static_cast<double>(static_cast<U>(static_cast<U>(from)-static_cast<U>(to)));
  } else {
    return static_cast<double>(from)-static_cast<double>(to);
  }
}

///The lowest elevation which is no more than `depth` below another
template<class T>
T LowestAllowed(const T elevation, const double depth){
  constexpr T lowest = std::numeric_limits<T>::lowest();
  if constexpr(std::is_integral_v<T>){
    using U = std::make_unsigned_t<T>;
    //Unsigned arithmetic can't overflow, unlike `elevation-lowest`
    const U available = static_cast<U>(static_cast<U>(elevation)-static_cast<U>(lowest));
    if(depth>=static_cast<double>(available))
      return lowest;
    return static_cast<T>(static_cast<U>(static_cast<U>(elevation)-static_cast<U>(depth)));
  } else {
    if(std::isinf(depth))
      return lowest;
    T ret = static_cast<T>(std::max(static_cast<double>(elevation)-depth, static_cast<double>(lowest)));
    while(static_cast<double>(elevation)-static_cast<double>(ret)>depth)
      ret = std::nextafter(ret, std::numeric_limits<T>::max());
    return ret;
  }
}

}
