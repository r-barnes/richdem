/**
  @file
  @brief Functions for calculating D8 flow directions

  Richard Barnes (rbarnes@umn.edu), 2015
*/
#pragma once

#include <richdem/common/logger.hpp>
#include <richdem/common/array2d.hpp>
#include <richdem/common/progress_bar.hpp>
#include <richdem/flowmet/elevation_drop.hpp>

namespace richdem {

/**
  @brief  Calculates the D8 flow direction of a cell
  @author Richard Barnes (rbarnes@umn.edu)

  This calculates the D8 flow direction of a cell using the D8
  neighbour system, as defined in utility.h. Cells on the edge
  of the grid flow off the nearest edge.

  Helper function for d8_flow_directions().

  @param[in]  &elevations  A DEM
  @param[in]  x            x coordinate of cell
  @param[in]  y            y coordinate of cell

  @returns The D8 flow direction of the cell
*/
template<class T>
static int d8_flow_dir(const Array2D<T> &elevations, const int x, const int y){
  const T e   = elevations(x,y);
  int flowdir = NO_FLOW;

  if (elevations.is_edge_cell(x,y)){
    if(elevations.is_top_left(x,y)){
      return 2;
    } else if(elevations.is_bottom_left(x,y)){
      return 8;
    } else if(elevations.is_top_right(x,y)){
      return 4;
    } else if(elevations.is_bottom_right(x,y)){
      return 6;
    } else if(elevations.is_left_col(x,y)){
      return 1;
    } else if(elevations.is_right_col(x,y)){
      return 5;
    } else if(elevations.is_top_row(x,y)){
      return 3;
    } else if(elevations.is_bottom_row(x,y)){
      return 7;
    }
  }

  //The edges of the DEM flow outwards, so all of an interior cell's neighbours are
  //in the grid. Water drains into NoData, so prefer it to any other neighbour.
  //Cardinal neighbours come first since they're closer.
  for(const int n: {1,3,5,7,2,4,6,8})
    if(elevations.is_no_data(x+d8x[n],y+d8y[n])){
      return n;
    }

  double steepest_slope = 0;
  for(int n=1;n<=8;n++){
    const T ne = elevations(x+d8x[n],y+d8y[n]);
    if(!(ne<e)){
      continue;
    }
    //Diagonal neighbours are farther away, so the steepest neighbour isn't
    //always the lowest
    const double slope = elevation_drop(e,ne)/d8r[n];
    if(flowdir==NO_FLOW || slope>steepest_slope){
      steepest_slope = slope;
      flowdir        = n;
    }
  }

  return flowdir;
}



//d8_flow_directions
/**
  @brief  Calculates the D8 flow directions of a DEM
  @author Richard Barnes (rbarnes@umn.edu)

  This calculates the D8 flow directions of a DEM. Its argument
  'flowdirs' will return a grid with flow directions using the D8
  neighbour system, as defined in utility.h. The choice of data type
  for array2d must be able to hold exact values for all neighbour
  identifiers (usually [-1,7]).

  Uses d8_flow_dir() as a helper function.

  @todo                    Combine dinf and d8 neighbour systems

  @param[in]  &elevations  A DEM
  @param[out] &flowdirs    Returns the flow direction of each cell
*/
template<class T, class U>
void d8_flow_directions(
  const Array2D<T> &elevations,
        Array2D<U> &flowdirs
){
  ProgressBar progress;

  RDLOG_ALG_NAME<<"D8 Flow Directions";
  RDLOG_CITATION<<"TODO";

  RDLOG_PROGRESS<<"Setting up the flow directions matrix...";
  flowdirs.resize(elevations);
  flowdirs.set_all(NO_FLOW);
  flowdirs.set_no_data(FLOWDIR_NO_DATA);

  RDLOG_PROGRESS<<"Calculating D8 flow directions...";
  progress.start( elevations.width()*elevations.height() );
  #pragma omp parallel for
  for(int y=0;y<elevations.height();y++){
    progress.update( y*elevations.width() );
    for(int x=0;x<elevations.width();x++)
      if(elevations.is_no_data(x,y)){
        flowdirs(x,y) = flowdirs.no_data();
      } else {
        flowdirs(x,y) = d8_flow_dir(elevations,x,y);
      }
  }
  RDLOG_TIME_USE<<"Succeeded in = "<<progress.stop()<<" s";
}

}
