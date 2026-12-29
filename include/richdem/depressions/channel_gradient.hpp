#pragma once

#include <cmath>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <string>
#include <type_traits>

namespace richdem {

inline void check_channel_gradient(const double gradient){
  if(!(gradient>=0) || std::isinf(gradient)){
    throw std::invalid_argument("The gradient of channels must be a non-negative number!");
  }
}

///Used for the levels of channels
template<class T>
using level_t = std::conditional_t<std::is_integral_v<T>, T, double>;

///Converts between elevations and the levels of channels
template<class T>
class ChannelGradient {
 public:
  explicit ChannelGradient(const double gradient){
    check_channel_gradient(gradient);
    if(gradient==0){
      return;
    }
    if constexpr(std::is_integral_v<T>){
      throw std::invalid_argument("Channels can only have a gradient if elevations are floating-point!");
    }
    unit  = std::exp2(std::floor(std::log2(gradient/2)));
    slope = std::ceil(gradient/unit)*unit;
    if(!(unit>0)){
      throw std::invalid_argument("The gradient is too small!");
    }
  }

  ///Whether channels slope
  explicit operator bool() const { return slope>0; }

  ///Level relative to a cell which is `steps` cells before one at which it's `level`
  level_t<T> before(const level_t<T> level, const uint64_t steps) const {
    if constexpr(std::is_integral_v<T>){
      return level;
    } else {
      return level+slope*static_cast<double>(steps);
    }
  }

  ///The reverse of before()
  level_t<T> after(const level_t<T> level, const uint64_t steps) const {
    if constexpr(std::is_integral_v<T>){
      return level;
    } else {
      return level-slope*static_cast<double>(steps);
    }
  }

  ///Lowest level which isn't below an elevation
  level_t<T> level(const T elevation) const {
    if constexpr(!std::is_integral_v<T>){
      if(slope>0){
        return std::ceil(elevation/unit)*unit;
      }
    }
    return elevation;
  }

  ///Make sure that channels near this elevation can be represented exactly
  void check(const T elevation) const {
    if constexpr(!std::is_integral_v<T>){
      if(slope>0 && std::abs(static_cast<double>(elevation))>std::ldexp(unit, std::numeric_limits<T>::digits)){
        throw std::invalid_argument(
          "The type of the elevations isn't precise enough for a gradient of "+std::to_string(slope)
          +" at an elevation of "+std::to_string(elevation)+". Use a larger gradient or a more precise type."
        );
      }
    }
  }

 private:
  double slope = 0;
  double unit  = 0; //All levels are multiples of this, unless there's no slope
};

}
