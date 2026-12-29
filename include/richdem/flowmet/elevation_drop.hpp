#pragma once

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

}
