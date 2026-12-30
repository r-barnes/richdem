#include <richdem/common/version.hpp>

namespace richdem {

std::string rd_hash(){
#ifndef RICHDEM_GIT_HASH
  #pragma message "Compiling without a git hash!"
  return "NO HASH SPECIFIED!";
#else
  return std::string(RICHDEM_GIT_HASH).substr(0,16);
#endif
}

std::string rd_compile_time(){
#ifndef RICHDEM_COMPILE_TIME
  #pragma message "Compiling without UTC compile time falling back to local!"
  return __DATE__ " " __TIME__;
#else
  return RICHDEM_COMPILE_TIME;
#endif
}

}
