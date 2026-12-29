#pragma once

#include <richdem/common/array2d.hpp>
#include <richdem/common/logger.hpp>
#include <richdem/common/progress_bar.hpp>

#include <cassert>
#include <cstdint>
#include <queue>
#include <stdexcept>

namespace richdem {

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
  using i_t = int64_t;

  Timer overall;
  overall.start();

  RDLOG_ALG_NAME<<"Generic Flow Accumulation Algorithm";

  accum.set_no_data(ACCUM_NO_DATA);

  const i_t  size       = accum.size();
  const auto is_no_data = [&](const i_t i){ return props[9*i]==NO_DATA_GEN; };

  //Calls func(neighbour, proportion) for each cell which receives flow from ci
  const auto for_receivers = [&](const i_t ci, const auto func){
    for(int n=1;n<=8;n++){
      const float p = props[9*ci+n];
      if(!(p>0)){ //False for NaN, so NaN doesn't direct flow
        continue;
      }
      const i_t ni = ci+accum.nshift(n);
      if(!is_no_data(ni)){
        func(ni, p);
      }
    }
  };

  //A negative accumulation could be mistaken for NoData
  for(i_t i=0;i<size;i++)
    if(!(accum(i)>=0) && !is_no_data(i)){ //True for NaN
      throw std::invalid_argument("The weights must not be negative or NaN!");
    }

  //Create dependencies array
  RDLOG_PROGRESS<<"Creating dependencies array..."<<std::endl;
  Array2D<int8_t> deps(accum.width(), accum.height(), 0);
  for(i_t i=0;i<size;i++)
    if(!is_no_data(i)){
      for_receivers(i, [&](const i_t ni, float){ deps(ni)++; });
    }

  //Find sources
  std::queue<int> q;
  i_t processed = 0;
  for(i_t i=0;i<size;i++)
    if(is_no_data(i)){
      processed++;
    } else if(deps(i)==0){
      q.emplace(i);
    }

  RDLOG_DEBUG<<"Source cells found = "<<q.size(); //TODO: Switch log target

  RDLOG_PROGRESS<<"Calculating flow accumulation...";
  ProgressBar progress;
  progress.start(size);
  while(!q.empty()){
    ++progress;

    const auto ci = q.front();
    q.pop();
    processed++;

    const auto c_accum = accum(ci);
    for_receivers(ci, [&](const i_t ni, const float p){
      //Converting large integers to `float` would alter them
      accum(ni) += static_cast<double>(p)*c_accum;
      if(--deps(ni)==0){
        q.emplace(ni);
      }
      assert(deps(ni)>=0);
    });
  }
  progress.stop();

  //Cells in a loop wait for each other forever
  if(processed!=size){
    throw std::invalid_argument("The flow proportions contain a loop!");
  }

  for(i_t i=0;i<size;i++)
    if(is_no_data(i)){
      accum(i) = accum.no_data();
    }

  RDLOG_TIME_USE<<"Wall-time       = "<<overall.stop()<<" s"     ;
}

}
