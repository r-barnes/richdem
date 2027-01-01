#pragma once

#include <richdem/common/array2d.hpp>
#include <richdem/common/logger.hpp>
#include <richdem/common/progress_bar.hpp>

#include <cstdint>
#include <stdexcept>
#include <string>
#include <vector>

namespace richdem {

/**
  @brief  Pass flow downstream, regardless of how its directions are stored

  Each cell passes on its flow once it has received flow from every cell upstream. This
  takes linear time and, besides the accumulation, one byte per cell plus four for each
  cell which is waiting in `ready`. If each cell has at most one receiver, none ever do.
  If flow divides, there are usually few, but in the worst case they're proportional to
  the size of the grid: say, a long channel whose cells each also feed a separate sink.

  @param[in,out] accum          Initially, the flow each cell generates. Afterwards, the
                                flow passing through it, or ACCUM_NO_DATA.
  @param[in]     size           Number of cells
  @param[in]     is_no_data     `is_no_data(i)` is whether cell `i` has no data
  @param[in]     for_receivers  `for_receivers(i, func)` must call
                                `func(receiver, proportion)` for each cell to which cell
                                `i` directs flow. NoData cells must neither direct nor
                                receive flow. It's called twice for each cell.
  @param[in]     name           What to call the source of the directions in errors

  Throws `std::invalid_argument` if flow goes in a loop or a cell generates negative flow.
*/
template<class A, class N, class R>
void pass_flow_downstream(A *const accum, const int64_t size, const N is_no_data, const R for_receivers, const std::string &name){
  //A negative accumulation could be mistaken for NoData
  for(int64_t i=0;i<size;i++)
    if(!(accum[i]>=0) && !is_no_data(i)){ //True for NaN
      throw std::invalid_argument("The weights must not be negative or NaN!");
    }

  //Number of neighbours from which each cell awaits flow
  constexpr uint8_t DONE = 255;
  std::vector<uint8_t> dependencies(size, 0);
  for(int64_t i=0;i<size;i++)
    for_receivers(i, [&](const int64_t ni, double){ dependencies[ni]++; });

  //Follow the flow for as long as it can be passed on. Where it divides, more than one cell
  //may become ready. The rest are set aside.
  constexpr int64_t NONE = -1;
  int64_t processed = 0;
  std::vector<uint32_t> ready; //Array2D has 32-bit indices
  for(int64_t start=0;start<size;start++){
    int64_t c = dependencies[start]==0 ? start : NONE;
    while(c!=NONE){
      dependencies[c] = DONE;
      processed++;
      const A flow = accum[c];
      int64_t next = NONE;
      for_receivers(c, [&](const int64_t ni, const double proportion){
        accum[ni] += proportion*flow;
        if(--dependencies[ni]!=0){
          return;
        }
        if(next==NONE){
          next = ni;
        } else {
          ready.push_back(static_cast<uint32_t>(ni));
        }
      });
      if(next==NONE && !ready.empty()){
        next = ready.back();
        ready.pop_back();
      }
      c = next;
    }
  }

  //Cells in a loop wait for each other forever
  if(processed!=size){
    throw std::invalid_argument(name+" contain a loop!");
  }

  for(int64_t i=0;i<size;i++)
    if(is_no_data(i)){
      accum[i] = ACCUM_NO_DATA;
    }
}

/**
  @brief  Calculate flow accumulation from flow proportions
  @author Richard Barnes (rbarnes@umn.edu)

  @param[in]     props   Array of `9*accum.size()` proportions, as described in
                         flowmet/apportion.hpp. Proportions which aren't positive,
                         including NaN, indicate no flow. Cells on the edge of the
                         grid must not direct flow off of it; this isn't checked.
  @param[in,out] accum   Initially, the amount of flow each cell generates. This must
                         not be negative or NaN, except in NoData cells. A good
                         default is 1, in which case the result is the number of
                         cells whose flow passes through each cell. Afterwards, the
                         flow passing through each cell, including the flow
                         generated within the cell itself.

  Throws `std::invalid_argument` if flow goes in a loop or a cell generates negative flow.
*/
template<class A>
void flow_accumulation_in_place(const float *const props, Array2D<A> &accum){
  Timer overall;
  overall.start();

  RDLOG_ALG_NAME<<"Generic Flow Accumulation Algorithm";

  accum.set_no_data(ACCUM_NO_DATA);

  const int64_t size    = accum.size();
  const auto is_no_data = [&](const int64_t i){ return props[9*i]==NO_DATA_GEN; };

  ProgressBar progress;
  progress.start(2*size);
  pass_flow_downstream(accum.data(), size, is_no_data, [&](const int64_t i, const auto func){
    ++progress;
    if(is_no_data(i)){
      return;
    }
    for(int n=1;n<=8;n++){
      const float p = props[9*i+n];
      if(!(p>0)){ //False for NaN, so NaN doesn't direct flow
        continue;
      }
      const int64_t ni = i+accum.nshift(n);
      if(!is_no_data(ni)){
        func(ni, p);
      }
    }
  }, "The flow proportions");
  progress.stop();

  RDLOG_TIME_USE<<"Wall-time       = "<<overall.stop()<<" s"     ;
}

}
