#pragma once

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <type_traits>

namespace richdem {

///How far `to` is below `from`. Requires `to<=from`. This is exact for integers
///of any size, for which `from-to` might overflow.
template<class T>
double elevation_drop(const T from, const T to){
  if constexpr(std::is_integral_v<T>){
    using U = std::make_unsigned_t<T>;
    return static_cast<double>(static_cast<U>(static_cast<U>(from)-static_cast<U>(to)));
  } else {
    return static_cast<double>(from)-static_cast<double>(to);
  }
}

///`a-b`. Unlike converting large integers to `double` before subtracting them,
///this doesn't lose small differences.
template<class T>
double elevation_difference(const T a, const T b){
  if constexpr(std::is_floating_point_v<T>){
    return static_cast<double>(a)-static_cast<double>(b);
  } else if constexpr(sizeof(T)<sizeof(int64_t)){
    return static_cast<double>(static_cast<int64_t>(a)-static_cast<int64_t>(b));
  } else {
    return a<b ? -elevation_drop(b,a) : elevation_drop(a,b);
  }
}

///The lowest elevation which is no more than `depth` below another
template<class T>
T lowest_allowed(const T elevation, const double depth){
  constexpr T lowest = std::numeric_limits<T>::lowest();
  if constexpr(std::is_integral_v<T>){
    using U = std::make_unsigned_t<T>;
    //Unsigned arithmetic can't overflow, unlike `elevation-lowest`
    const U available = static_cast<U>(static_cast<U>(elevation)-static_cast<U>(lowest));
    if(depth>=static_cast<double>(available)){
      return lowest;
    }
    return static_cast<T>(static_cast<U>(static_cast<U>(elevation)-static_cast<U>(depth)));
  } else {
    if(std::isinf(depth)){
      return lowest;
    }
    T ret = static_cast<T>(std::max(static_cast<double>(elevation)-depth, static_cast<double>(lowest)));
    while(static_cast<double>(elevation)-static_cast<double>(ret)>depth){
      ret = std::nextafter(ret, std::numeric_limits<T>::max());
    }
    return ret;
  }
}

}
