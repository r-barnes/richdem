#pragma once

#include <cstdint>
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

}
