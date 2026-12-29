/**
  @file
  @brief Terrain attributes that can only be calculated with Tarboton's D-infinity flow metric
  @author Richard Barnes (rbarnes@umn.edu), 2015

  This file implements the D-infinite flow routing method originally described by
  Tarboton (1997). It incorporates minor alterations and additional safe-guards
  described in Barnes (2013, TODO).
*/

#pragma once

#include <richdem/common/array2d.hpp>
#include <richdem/common/constants.hpp>
#include <richdem/common/progress_bar.hpp>
#include <richdem/flowmet/elevation_drop.hpp>

#include <algorithm>
#include <cassert>
#include <cmath>
#include <queue>
#include <stdexcept>

namespace richdem {

/**
  @brief  Calculate the surface of a digital elevation model
  @author Jenness (2004), Richard Barnes (rbarnes@umn.edu)

    Calculates the surface area of a digital elevation model by connecting the
    central points of cells with triangles and then calculating the area of the
    portion of each triangle which falls within the focal cell. The method is
    described in detail in Jenness (2004)
    <doi:10.2193/0091-7648(2004)032[0829:CLSAFD]2.0.CO;2>

  @param[in]  &elevations   A grid of elevations
  @param[in]   cell         Dimensions of a cell
  @param[in]   zscale       DEM is scaled by this factor prior to calculation

  @return The surface area of the digital elevation model
*/
template <class T>
double dem_surface_area(
  const Array2D<T> &elevations,
  const CellSize cell,
  const double zscale
){
  ProgressBar progress;

  std::cerr<<"\nA DEM Surface Elevation"<<std::endl;
  std::cerr<<"C Jenness, J.S., 2004. Calculating landscape surface area from digital elevation models. Wildlife Society Bulletin 32, 829--839. doi:10.2193/0091-7648(2004)032[0829:CLSAFD]2.0.CO;2"<<std::endl;

  //Using double as an accumulator here is important! Testing this algorithm
  //using the Boost Numeric Interval library should data such as follows:
  //Single-precision sum            = 2.14851e+09
  //Double-precision sum            = 1.61629e+10
  //Single-precision interval Width = 1.09655e+14
  //Single-precision interval Lower = 1.07436e+09
  //Single-precision interval Upper = 1.09656e+14
  //Double-precision interval Width = 181.906
  //Double-precision interval Lower = 1.61629e+10
  //Double-precision interval Upper = 1.61629e+10

  //The upshot is that there is significant uncertainty associated with the
  //floating-point accumulator while the double accumulator has negligible
  //uncertainty.
  double area = 0;

  //TODO: This algorithm would benefit from GPU integration
  progress.start(elevations.size());
  #pragma omp parallel for reduction(+:area)
  for(int y=0;y<elevations.height();y++){
    progress.update( y*elevations.width() );
    for(int x=0;x<elevations.width();x++){
      if(elevations.is_no_data(x,y)){
        continue;
      }

      //We sum into `cell_area` rather than `area` so that our values are larger
      //when we add to `area`. This helps prevent small numbers from being
      //"swallowed" by large numbers, and other floating-point stuff.
      double cell_area = 0;

      //Loop through neighbours
      for(int n=1;n<=8;n++){
        //This is the next neighbour, which forms part of the triangle
        int nn = n+1;
        if(nn==9){ //Wrap around
          nn = 1;
        }

        //In each triangle one neighbour is in the diagonal direction and one is
        //in a straight direction.
        int dn  = n;   //Diagonal Neighbour
        int ndn = nn;  //Not-diagonal neighbour

        //As we walk around half of the time we'll misidentify the diagonal
        //neighbour, but we can fix that here by swapping the labels we just
        //gave the neighbours
        if(!n8_diag[dn]){
          std::swap(dn,ndn);
        }

        const T my_elev = elevations(x,y);

        //Deal with the possibility that the neighbouring cells do not exist. In
        //this case, we pretend that they do exist and are at the same height as
        //the focal cell.
        const auto neighbour_elev = [&](const int d){
          const int nx = x+d8x[d];
          const int ny = y+d8y[d];
          return (elevations.in_grid(nx,ny) && !elevations.is_no_data(nx,ny)) ? elevations(nx,ny) : my_elev;
        };
        const T dn_elev  = neighbour_elev(dn);
        const T ndn_elev = neighbour_elev(ndn);

        const double planar_dist_ndn = (d8y[ndn] == 0)?cell.x:cell.y; //Distance between focal cell and non-diagonal neighbour
        const double planar_dist_bn  = (d8y[ndn] == 0)?cell.y:cell.x; //Distance between the neighbour cells

        //Subtract before scaling so that small differences between large elevations aren't lost
        const double elev_diff_ndn = zscale*elevation_difference(ndn_elev,my_elev); //Between focal and non-diagonal
        const double elev_diff_bn  = zscale*elevation_difference(dn_elev,ndn_elev); //Between neighbours

        //The triangle has a right angle when seen from above, so the cross product of
        //these two sides is simple. Its length is twice the triangle's area. Unlike
        //Heron's formula, this is accurate for triangles which are very steep and never
        //gives less than the planar area.
        const double cx = elev_diff_ndn*planar_dist_bn;
        const double cy = elev_diff_bn *planar_dist_ndn;
        const double cz = planar_dist_ndn*planar_dist_bn;

        //A quarter of the triangle is within the boundary of the focal cell
        cell_area += std::sqrt(cx*cx+cy*cy+cz*cz)/8;
      }

      area += cell_area;
    }
  }
  std::cerr<<"p Succeeded in = "<<progress.stop()<<" s"<<std::endl;

  if(!std::isfinite(area)){
    throw std::invalid_argument("The differences in elevation are too large to calculate the surface area!");
  }

  //Rounding may put the area of flat terrain ever so slightly below this
  const double dem_planar_area = elevations.num_data_cells()*cell.area();
  return std::max(area, dem_planar_area);
}



enum class PerimType {
  CELL_COUNT,    ///< Counts # of cells bordering DEM edges or NoData cells
  SQUARE_EDGE,   ///< Adds all cell edges bordering DEM edges or NoData cells
};

/**
  @brief  Calculates the perimeter of a digital elevation model
  @author Richard Barnes (rbarnes@umn.edu)

  @param[in]  &arr
  @param[in]  cell        Dimensions of a cell
  @param[in]  perim_type  A `PerimType` value indicating how to calculate the
                          perimeter.

  @return The perimeter of the digital elevation model
*/
template <class T>
double perimeter(
  const Array2D<T> &arr,
  const CellSize cell,
  const PerimType perim_type
){
  ProgressBar progress;

  std::cerr<<"\nA DEM Perimeter"<<std::endl;
  std::cerr<<"C TODO"<<std::endl;

  unsigned int vertical_edges   = 0;
  unsigned int horizontal_edges = 0;
  unsigned int cell_edges       = 0;

  //TODO: This algorithm would benefit from GPU integration
  progress.start(arr.size());
  #pragma omp parallel for reduction(+:cell_edges) reduction(+:vertical_edges) reduction(+:horizontal_edges)
  for(int y=0;y<arr.height();y++){
    progress.update( y*arr.width() );
    for(int x=0;x<arr.width();x++){
      if(arr.is_no_data(x,y)){
        continue;
      }

      if(perim_type==PerimType::CELL_COUNT){
        for(int n=1;n<=8;n++){
          if(!arr.in_grid(x+d8x[n],y+d8y[n])){
            cell_edges++;
            break;
          }
        }
      } else if(perim_type==PerimType::SQUARE_EDGE){
        for(int n=1;n<=8;n++){
          if(!arr.in_grid(x+d8x[n],y+d8y[n]) || arr.is_no_data(x+d8x[n],y+d8y[n])){
            if(d8x[n]==0){ //Pointing at a cell above or below, so horizontal edge
              horizontal_edges++;
            } else if(d8y[n]==0){ //Point at cell left or right, so vertical edge
              vertical_edges++;
            }
          }
        }
      } else {
        throw std::runtime_error("Unrecognised PerimType!");
      }
    }
  }
  std::cerr<<"p Succeeded in = "<<progress.stop()<<" s"<<std::endl;

  if(perim_type==PerimType::CELL_COUNT){
    return cell_edges;
  } else if(perim_type==PerimType::SQUARE_EDGE){
    return horizontal_edges*cell.x+vertical_edges*cell.y;
  } else {
    throw std::runtime_error("Unrecognised PerimType!");
  }
}



/**
  @brief  Applies a bucket-fill paint operation to one raster based on another
  @author Richard Barnes (rbarnes@umn.edu)

  @param[in]      &check_raster  Raster whose values are checked for the bucket_fill
  @param[in,out]  &set_raster    Raster whose values are set by the bucket_fill.
                                 If `set_raster` already has `set_value`, then
                                 the FloodFill won't progress over it. This
                                 avoids needing a separate visisted raster.
  @param[in]      check_value  Value in `check_raster` which indicates a value
                               in `set_raster` should be set
  @param[in]      set_value    Value that `set_raster` is set to
  @param[in]      &seed        Vector of seed cells to seed the bucket_fill
*/
template<Topology topo, class T, class U>
void bucket_fill(
  const Array2D<T>    &check_raster,
  Array2D<U>          &set_raster,
  const T             &check_value,
  const U             &set_value,
  std::vector<size_t> &seeds
){
  if(check_raster.width()!=set_raster.width() || check_raster.height()!=set_raster.height()){
    throw std::runtime_error("Rasters must have the same dimension for bucket_fill!");
  }

  static_assert(topo==Topology::D8 || topo==Topology::D4);
  constexpr auto dx = get_dx_for_topology<topo>();
  constexpr auto dy = get_dy_for_topology<topo>();
  constexpr auto nmax = get_nmax_for_topology<topo>();

  while(!seeds.empty()){
    const auto c = seeds.back();
    seeds.pop_back();

    if(check_raster(c)!=check_value || set_raster(c)==set_value){
      continue;
    }

    set_raster(c) = set_value;

    const auto [cx, cy] = check_raster.i_to_xy(c);

    for(int n=1;n<=nmax;n++){
      if(!check_raster.in_grid(cx+dx[n],cy+dy[n])){
        continue;
      }

      const auto ni = check_raster.xy_to_i(cx+dx[n], cy+dy[n]);

      if(check_raster(ni)==check_value && set_raster(ni)!=set_value){
        seeds.emplace_back(ni);
      }
    }
  }
}



/**
  @brief  Applies a bucket-fill paint operation to one raster based on another
          starting from the edges.
  @author Richard Barnes (rbarnes@umn.edu)

  @param[in]      &check_raster  Raster whose values are checked for the bucket_fill
  @param[in,out]  &set_raster    Raster whose values are set by the bucket_fill.
                                 If `set_raster` already has `set_value`, then
                                 the FloodFill won't progress over it. This
                                 avoids needing a separate visisted raster.
  @param[in]      check_value  Value in `check_raster` which indicates a value
                               in `set_raster` should be set
  @param[in]      set_value    Value that `set_raster` is set to
*/
template<Topology topo, class T, class U>
void bucket_fill_from_edges(
  const Array2D<T>   &check_raster,
  Array2D<U>         &set_raster,
  const T            &check_value,
  const U            &set_value
){
  std::vector<size_t> seeds;
  seeds.reserve(2*check_raster.width()+2*check_raster.height());
  for(int y=0;y<check_raster.height();y++){
    seeds.emplace_back(check_raster.xy_to_i(0,y));
    seeds.emplace_back(check_raster.xy_to_i(check_raster.width()-1,y));
  }
  for(int x=0;x<check_raster.width();x++){
    seeds.emplace_back(check_raster.xy_to_i(x,0));
    seeds.emplace_back(check_raster.xy_to_i(x,check_raster.height()-1));
  }
  bucket_fill<topo>(check_raster, set_raster, check_value, set_value, seeds);
}

}
