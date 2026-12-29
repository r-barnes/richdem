#pragma once

#include <algorithm>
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
    //Multiples of `unit` have to be representable. Not even a channel with 2^64 cells can fall
    //far enough to overflow, given that check() limits elevations.
    if(gradient/2<static_cast<double>(std::numeric_limits<T>::denorm_min())){
      throw std::invalid_argument("The gradient is too small!");
    }
    if(gradient>std::ldexp(static_cast<double>(std::numeric_limits<T>::max()), -70)){
      throw std::invalid_argument("The gradient is too large!");
    }
    unit  = std::exp2(std::floor(std::log2(gradient/2)));
    slope = std::ceil(gradient/unit)*unit;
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

  ///Make sure that channels which begin near this elevation can be represented exactly
  void check(const T elevation) const {
    check_magnitude(elevation);
  }

  ///Elevation of a cell which is lowered to a level. Channels can fall below every elevation
  ///passed to check(), so this makes sure that the result is exact. Otherwise, channels could
  ///have flat parts or be too deep.
  T elevation(const level_t<T> level) const {
    check_magnitude(level);
    return static_cast<T>(level);
  }

 private:
  void check_magnitude(const level_t<T> z) const {
    if constexpr(!std::is_integral_v<T>){
      //Levels are doubles. Leave room in them for adding the greatest possible fall.
      constexpr int digits = std::min(std::numeric_limits<T>::digits, 52);
      if(slope>0 && !(std::abs(z)<=std::ldexp(unit, digits))){
        throw std::invalid_argument(
          "The type of the elevations isn't precise enough for a gradient of "+std::to_string(slope)
          +" at an elevation of "+std::to_string(z)+". Use a larger gradient or a more precise type."
        );
      }
    }
  }

  double slope = 0;
  double unit  = 0; //All levels are multiples of this, unless there's no slope
};

///Channels are new elevations, so they could happen to be the same as NoData
[[noreturn]] inline void throw_channel_is_no_data(){
  throw std::invalid_argument("A channel has the same elevation as NoData! Use a different NoData value.");
}

}
