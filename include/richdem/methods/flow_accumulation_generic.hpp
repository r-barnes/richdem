#pragma once

#include <richdem/common/array2d.hpp>
#include <richdem/common/logger.hpp>
#include <richdem/common/progress_bar.hpp>

#include <queue>

namespace richdem {


/**
  @brief  Calculate flow accumulation from a flow metric array
  @author Richard Barnes (rbarnes@umn.edu)

  Given a flow metric function \p func, this calculations the flow accumulation.

  @param[in]     func         The flow metric to use
  @param[in]     &elevations  An elevation field
  @param[in,out] &accum       Accumulation matrix: must be already initialized
  @param[in]     args         Arguments passed to the flow metric (e.g. exponent)

  @pre
    1. The accumulation matrix must already be initialized to the amount of flow
       each cell will generate. A good default value is 1, in which case the
       accumulation matrix will be modified to show how many cells' flow
       ultimately passes through each cell.

  @post
    1. \p accum is modified so that each cell indicates how much upstrema flow
       passes through it (in addition to flow generated within the cell itself).
*/
template<class A>
void flow_accumulation_in_place(const Array3D<float> &props, Array2D<A> &accum){
  Timer overall;
  overall.start();

  RDLOG_ALG_NAME<<"Generic Flow Accumulation Algorithm";

  accum.set_no_data(ACCUM_NO_DATA);

  if(accum.width()!=props.width() || accum.height()!=props.height()){
    throw std::runtime_error("Accumulation array must have same dimensions as proportions array!");
  }

  //Create dependencies array
  RDLOG_PROGRESS<<"Creating dependencies array..."<<std::endl;
  Array2D<int8_t> deps(props, 0);
  for(int y=1;y<props.height()-1;y++)
  for(int x=1;x<props.width()-1;x++){
    const int ci = accum.xy_to_i(x,y);
    if(props.is_no_data(ci)){
      continue;
    }
    for(int n=1;n<=8;n++)
      if(props(x,y,n)>0){
        const int ni = ci + accum.nshift(n);
        deps(ni)++;
      }
  }

  //Find sources
  std::queue<int> q;
  for(auto i=deps.i0();i<deps.size();i++)
    if(deps(i)==0 && !props.is_no_data(i)){
      q.emplace(i);
    }

  RDLOG_DEBUG<<"Source cells found = "<<q.size(); //TODO: Switch log target

  RDLOG_PROGRESS<<"Calculating flow accumulation...";
  ProgressBar progress;
  progress.start(props.size());
  while(!q.empty()){
    ++progress;

    const auto ci = q.front();
    q.pop();

    assert(!props.is_no_data(ci));

    const auto c_accum = accum(ci);

    for(int n=1;n<=8;n++){
      if(props.get_in(ci,n)<=0){ //No Flow in this direction or other flags
        continue;
      }
      const int ni = ci+accum.nshift(n);
      if(props.is_no_data(ni)){
        continue;
      }
      accum(ni) += props.get_in(ci,n)*c_accum;
      if(--deps(ni)==0){
        q.emplace(ni);
      }
      assert(deps(ni)>=0);
    }
  }
  progress.stop();

  for(auto i=props.i0();i<props.size();i++)
    if(props.is_no_data(i)){
      accum(i) = accum.no_data();
    }

  RDLOG_TIME_USE<<"Wall-time       = "<<overall.stop()<<" s"     ;
}

}
