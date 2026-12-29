/**
  @file
  @brief Defines the Priority-Flood algorithm described by Zhou, G., Sun, Z., Fu, S., 2016. An efficient variant of the Priority-Flood algorithm for filling depressions in raster digital elevation models. Computers & Geosciences 90, Part A, 87 – 96. doi:http://dx.doi.org/10.1016/j.cageo.2016.02.021.

    The code herein has been extensive modified by Richard Barnes (rbarnes@umn.edu) for inclusion with RichDEM.

  Richard Barnes (rbarnes@umn.edu), 2015
*/
#pragma once

#include <richdem/common/array2d.hpp>
#include <richdem/common/logger.hpp>
#include <richdem/common/timer.hpp>
#include <richdem/depressions/flood_seeds.hpp>

#include <iostream>
#include <map>
#include <queue>
#include <vector>

namespace richdem {

typedef char label_t;

template<class elev_t>
void process_trace_que_onepass(
  Array2D<elev_t> &dem,
  Array2D<label_t> &labels,
  std::queue<int> &traceQueue,
  std::priority_queue<std::pair<elev_t, int>, std::vector< std::pair<elev_t, int> >, std::greater< std::pair<elev_t, int> > > &priorityQueue
){
  while (!traceQueue.empty()){
    auto c = traceQueue.front();
    traceQueue.pop();

    bool bInPQ = false;
    for(int n=1;n<=8;n++){
      const int ni = dem.n_to_i(c, d8x[n], d8y[n]);
      if(ni==-1){
        continue;
      }

      if(labels(ni)!=0){
        continue;
      }

      //The neighbour is unprocessed and higher than the central cell
      if(dem(c)<dem(ni)){
        traceQueue.emplace(ni);
        labels(ni) = labels(c);
        continue;
      }

      //Decide  whether (nx, ny) is a true border cell
      if (!bInPQ) {
        bool isBoundary = true;
        for(int nn=1;nn<=8;nn++){
          int nni = dem.n_to_i(ni, d8x[n], d8y[n]);
          if(nni==-1){
            continue;
          }

          if (labels(nni)!=0 && dem(nni)<dem(ni)){
            isBoundary = false;
            break;
          }
        }
        if(isBoundary){
          priorityQueue.emplace(dem(c),c);
          bInPQ = true;
        }
      }
    }
  }
}

template<class elev_t>
void process_pit_onepass(
  elev_t c_elev,
  Array2D<elev_t> &dem,
  Array2D<label_t> &labels,
  std::queue<int> &depressionQue,
  std::queue<int> &traceQueue
){
  while (!depressionQue.empty()){
    auto c = depressionQue.front();
    depressionQue.pop();

    for(int n=1;n<=8;n++){
      const int ni = dem.n_to_i(c, d8x[n], d8y[n]);
      if(ni==-1){
        continue;
      }

      if(labels(ni)!=0){
        continue;
      }

      labels(ni) = labels(c);

      if (dem(ni) > c_elev) { //Slope cell
        traceQueue.emplace(ni);
      } else {                //Depression cell
        dem(ni) = c_elev;
        depressionQue.emplace(ni);
      }
    }
  }
}

/**
  @brief  Fills all pits and removes all digital dams from a DEM, quickly
  @author G. Zhou, Z. Sun, S. Fu, Richard Barnes (this implementation)

    Works similarly to the Priority-Flood described by Barnes et al. (2014), but
    reduces the number of items which must pass through the priority queue, thus
    achieving greater efficiencies.

  @param[in,out]  &dem   A grid of cell elevations

  @pre
    1. **elevations** contains the elevations of every cell or a value _NoData_
       for cells not part of the DEM. Water can drain into
       these.

  @post
    1. **elevations** contains the elevations of every cell or a value _NoData_
       for cells not part of the DEM.
    2. **elevations** contains no landscape depressions or digital dams.
*/
template<class elev_t>
void priority_flood_zhou2016(
  Array2D<elev_t> &dem
){
  std::queue<int> traceQueue;
  std::queue<int> depressionQue;

  RDLOG_ALG_NAME<<"Priority-Flood (Zhou2016 version)";
  RDLOG_CITATION<<"Zhou, G., Sun, Z., Fu, S., 2016. An efficient variant of the Priority-Flood algorithm for filling depressions in raster digital elevation models. Computers & Geosciences 90, Part A, 87 – 96. doi:http://dx.doi.org/10.1016/j.cageo.2016.02.021";

  Timer timer;
  timer.start();

  Array2D<label_t> labels;
  labels.resize(dem);

  labels.set_all(0);

  std::priority_queue<std::pair<elev_t, int>, std::vector< std::pair<elev_t, int> >, std::greater< std::pair<elev_t, int> > > priorityQueue;

  seed_priority_flood<Topology::D8>(dem, labels, [&](const int x, const int y){
    const int i = dem.xy_to_i(x,y);
    priorityQueue.emplace(dem(i),i);
  }, label_t(10));

  while (!priorityQueue.empty()){
    std::pair<elev_t, int> c = priorityQueue.top();
    priorityQueue.pop();

    labels(c.second) = 10;

    for(int n=1;n<=8;n++){
      const int ni = dem.n_to_i(c.second, d8x[n], d8y[n]);
      if(ni==-1){
        continue;
      }

      if(labels(ni)!=0){
        continue;
      }

      labels(ni) = labels(c.second);

      if(dem(ni)<=c.first){ //Depression cell
        dem(ni) = c.first;
        depressionQue.emplace(ni);
        process_pit_onepass(c.first,dem,labels,depressionQue,traceQueue);
      } else {          //Slope cell
        traceQueue.emplace(ni);
      }
      process_trace_que_onepass(dem,labels,traceQueue,priorityQueue);
    }
  }

  timer.stop();
  RDLOG_TIME_USE<<"Zhou2016 wall-time = "<<timer.accumulated()<<" s";
}

}
