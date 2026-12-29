#pragma once

#include <cmath>
#include <limits>
#include <type_traits>

#include <richdem/flowmet/elevation_drop.hpp>
#include <richdem/common/logger.hpp>
#include <richdem/common/array2d.hpp>
#include <richdem/common/constants.hpp>
#include <richdem/common/progress_bar.hpp>

namespace richdem {

//d8_SPI
/**
  @brief  Calculates the SPI terrain attribute
  @author Richard Barnes (rbarnes@umn.edu)

  \f$(\textit{CellSize}\cdot\textit{FlowAccumulation}+0.001)\cdot(\frac{1}{100}\textit{PercentSlope}+0.001)\f$

  @param[in]   &flow_accumulation   A flow accumulation grid (flow_accumulation_in_place())
  @param[in]   &riserun_slope       A percent_slope grid (d8_slope())
  @param[out]  &result              Altered to return the calculated SPI
  @param[in]   cell_area            Area of a single cell

  @pre \p flow_accumulation and \p percent_slope must be the same size

  @post \p result takes the dimensions of \p flow_accumulation

  @todo Generalize for float and int grids
*/

template<class T, class U, class V>
void ta_spi(
  const Array2D<T> &flow_accumulation,
  const Array2D<U> &riserun_slope,
        Array2D<V> &result,
  const double cell_area
){
  Timer timer;

  RDLOG_ALG_NAME<<"d8_SPI";
  //TODO: CITATION

  if(flow_accumulation.width()!=riserun_slope.width() || flow_accumulation.height()!=riserun_slope.height()){
    throw std::runtime_error("Couldn't calculate SPI! The input matricies were of unequal dimensions!");
  }

  RDLOG_PROGRESS<<"Setting up the SPI matrix..."<<std::flush;
  result.resize(flow_accumulation);
  result.set_no_data(-1);  //Log(x) can't take this value of real inputs, so we're good

  RDLOG_PROGRESS<<"Calculating SPI...";
  timer.start();
  #pragma omp parallel for collapse(2)
  for(int x=0;x<flow_accumulation.width();x++)
    for(int y=0;y<flow_accumulation.height();y++)
      if(flow_accumulation.is_no_data(x,y) || riserun_slope.is_no_data(x,y)){
        result(x,y)=result.no_data();
      } else {
        result(x,y)=log( (flow_accumulation(x,y)/cell_area) * (riserun_slope(x,y)+0.001) );
      }
  RDLOG_TIME_USE<<"succeeded in "<<timer.stop()<<"s.";
}






//d8_CTI
/**
  @brief  Calculates the CTI terrain attribute
  @author Richard Barnes (rbarnes@umn.edu)

  \f$\log{\frac{\textit{CellSize}\cdot\textit{FlowAccumulation}+0.001}{\frac{1}{100}\textit{PercentSlope}+0.001}}\f$

  @param[in]  &flow_accumulation    A flow accumulation grid (flow_accumulation_in_place())
  @param[in]  &riserun_slope        A percent_slope grid (d8_slope())
  @param[out] &result               Altered to return the calculated SPI
  @param[in]   cell_area            Area of a single cell

  @pre \p flow_accumulation and \p percent_slope must be the same size

  @post \p result takes the dimensions of \p flow_accumulation

  @todo Generalize for float and int grids
*/
template<class T, class U, class V>
void ta_cti(
  const Array2D<T> &flow_accumulation,
  const Array2D<U> &riserun_slope,
        Array2D<V> &result,
  const double cell_area
){
  Timer timer;

  RDLOG_ALG_NAME<<"d8_CTI";

  if(flow_accumulation.width()!=riserun_slope.width() || flow_accumulation.height()!=riserun_slope.height()){
    throw std::runtime_error("Couldn't calculate CTI! The input matricies were of unequal dimensions!");
  }

  RDLOG_PROGRESS<<"Setting up the CTI matrix..."<<std::flush;
  result.resize(flow_accumulation);
  result.set_no_data(-1);  //Log(x) can't take this value of real inputs, so we're good
  RDLOG_PROGRESS<<"succeeded.";

  RDLOG_PROGRESS<<"Calculating CTI..."<<std::flush;
  timer.start();
  #pragma omp parallel for collapse(2)
  for(int x=0;x<flow_accumulation.width();x++)
    for(int y=0;y<flow_accumulation.height();y++)
      if(flow_accumulation.is_no_data(x,y) || riserun_slope.is_no_data(x,y)){
        result(x,y)=result.no_data();
      } else {
        result(x,y)=log( (flow_accumulation(x,y)/cell_area) / (riserun_slope(x,y)+0.001) );
      }
  RDLOG_TIME_USE<<"succeeded in "<<timer.stop()<<"s.";
}



//d8_terrain_attrib_helper
/**
  @brief  Calculate a variety of terrain attributes
  @author Richard Barnes (rbarnes@umn.edu), Burrough (1998)

  This calculates a variety of terrain attributes according
  to the work of Burrough 1998's "Principles of Geographical
  Information Systems" (p. 190). Algorithms and helpful ArcGIS
  pages are noted in comments in the code.

  @param[in]  &elevations      An elevation grid
  @param[in]  x0          X coordinate of cell to perform calculation on
  @param[in]  y0          Y coordinate of cell to perform calculation on
  @param[out]  &rise_over_run
    Returns rise-over-run slope as per Horn 1981
  @param[out]  &aspect
    Returns aspect as per Horn 1981 in degrees [0,360). Degrees increase
    in a clockwise fashion. 0 is north, -1 indicates a flat surface.
  @param[out]  &curvature
    Returns the difference of profile and planform curvatures
    (TODO: Clarify, this is from ArcGIS and was poorly described)
  @param[out]  &profile_curvature
    Returns the profile curvature as per Zevenbergen and Thorne 1987.
    0 indicates a flat surface.
  @param[out]  &planform_curvature
    Returns the planform curvature as per Zevenbergen and Thorne 1987.
    0 indicates a flat surface.

  @pre This function should never be called on a NoData cell
*/

class TA_Setup_Vars {
 public:
  double a,b,c,d,e,f,g,h,i;
};

class TA_Setup_Curves_Vars {
 public:
  double L,D,E,F,G,H;
};



/*
Slope derived from ArcGIS help at:
http://webhelp.esri.com/arcgiSDEsktop/9.3/index.cfm?TopicName=How%20Slope%20works
http://help.arcgis.com/en/arcgisdesktop/10.0/help/index.html#/How_Slope_works/009z000000vz000000/

Cells are identified as
Aspect derived from AcrGIS help at:
http://help.arcgis.com/en/arcgisdesktop/10.0/help/index.html#/How_Aspect_works/00q900000023000000/
http://help.arcgis.com/en/arcgisdesktop/10.0/help/index.html#/How_Aspect_works/009z000000vp000000/

Curvature dervied from ArcGIS help at:
http://help.arcgis.com/en/arcgisdesktop/10.0/help/index.html#//00q90000000t000000
http://blogs.esri.com/esri/arcgis/2010/10/27/understanding-curvature-rasters/

Expanded ArcGIS curvature info
http://support.esri.com/en/knowledgebase/techarticles/detail/21942
*/

//a b c
//d e f
//g h i
//Deal with grid edges and NoData values in the manner suggested by
//ArcGIS. Note that this function should never be called on a NoData cell

template<class T>
static inline TA_Setup_Vars terrain_setup(const Array2D<T> &elevations, const int x, const int y, const float zscale){
  const T centre = elevations(x,y);

  //The attributes only depend on differences of elevation. double can't hold every
  //64-bit integer, so subtract the central cell from these first.
  const auto convert = [&](const T z) -> double {
    if constexpr(std::is_integral_v<T> && sizeof(T)==8){
      return elevation_difference(z,centre);
    } else {
      return z;
    }
  };

  TA_Setup_Vars tsv;
  tsv.a=tsv.b=tsv.c=tsv.d=tsv.e=tsv.f=tsv.g=tsv.h=tsv.i=convert(centre);
  if(elevations.in_grid(x-1,y-1) && !elevations.is_no_data(x-1,y-1)){
    tsv.a = convert(elevations(x-1,y-1));
  }
  if(elevations.in_grid(x-1,y  ) && !elevations.is_no_data(x-1,y  )){
    tsv.d = convert(elevations(x-1,y  ));
  }
  if(elevations.in_grid(x-1,y+1) && !elevations.is_no_data(x-1,y+1)){
    tsv.g = convert(elevations(x-1,y+1));
  }
  if(elevations.in_grid(x  ,y-1) && !elevations.is_no_data(x  ,y-1)){
    tsv.b = convert(elevations(x  ,y-1));
  }
  if(elevations.in_grid(x  ,y+1) && !elevations.is_no_data(x  ,y+1)){
    tsv.h = convert(elevations(x  ,y+1));
  }
  if(elevations.in_grid(x+1,y-1) && !elevations.is_no_data(x+1,y-1)){
    tsv.c = convert(elevations(x+1,y-1));
  }
  if(elevations.in_grid(x+1,y  ) && !elevations.is_no_data(x+1,y  )){
    tsv.f = convert(elevations(x+1,y  ));
  }
  if(elevations.in_grid(x+1,y+1) && !elevations.is_no_data(x+1,y+1)){
    tsv.i = convert(elevations(x+1,y+1));
  }

  tsv.a *= zscale;
  tsv.b *= zscale;
  tsv.c *= zscale;
  tsv.d *= zscale;
  tsv.e *= zscale;
  tsv.f *= zscale;
  tsv.g *= zscale;
  tsv.h *= zscale;
  tsv.i *= zscale;

  return tsv;
}

template<class T>
static inline TA_Setup_Curves_Vars terrain_curvature_setup(const Array2D<T> &elevations, const int x, const int y, const CellSize cell, const float zscale){
  const TA_Setup_Vars tsv = terrain_setup(elevations, x, y, zscale);

  TA_Setup_Curves_Vars tscv;
  //Z1 Z2 Z3   a b c
  //Z4 Z5 Z6   d e f
  //Z7 Z8 Z9   g h i
  //Curvatures in the manner of Zevenbergen and Thorne 1987

  tscv.L  = cell.x;
  tscv.D  = ( (tsv.d+tsv.f)/2 - tsv.e) / tscv.L / tscv.L;  //D = [(Z4 + Z6) /2 - Z5] / L^2
  tscv.E  = ( (tsv.b+tsv.h)/2 - tsv.e) / tscv.L / tscv.L;  //E = [(Z2 + Z8) /2 - Z5] / L^2
  tscv.F  = (-tsv.a+tsv.c+tsv.g-tsv.i)/4/tscv.L/tscv.L;    //F = (-Z1+Z3+Z7-Z9)/(4L^2)
  tscv.G  = (-tsv.d+tsv.f)/2/tscv.L;                       //G = (-Z4+Z6)/(2L)
  tscv.H  = (tsv.b-tsv.h)/2/tscv.L;                        //H = (Z2-Z8)/(2L)

  return tscv;
}

///@brief  Calculates aspect in degrees in the manner of Horn 1981
///@return Aspect in degrees in the manner of Horn 1981
//ArcGIS doesn't use cell size for aspect calculations.
template<class T>
static inline double terrain_aspect(const Array2D<T> &elevations, const int x, const int y, const CellSize cell, const float zscale){
  const auto tsv = terrain_setup(elevations,x,y,zscale);

  //See p. 18 of Horn (1981)
  double dzdx       = ( (tsv.c+2*tsv.f+tsv.i) - (tsv.a+2*tsv.d+tsv.g) ) / 8 / cell.x;
  double dzdy       = ( (tsv.g+2*tsv.h+tsv.i) - (tsv.a+2*tsv.b+tsv.c) ) / 8 / cell.y;
  if(dzdx==0 && dzdy==0){
    return -1; //The surface is flat, so it doesn't face any direction
  }
  double the_aspect = 180.0/M_PI*atan2(dzdy,-dzdx);
  if(the_aspect<0){
    return 90-the_aspect;
  } else if(the_aspect>90.0){
    return 360.0-the_aspect+90.0;
  } else {
    return 90.0-the_aspect;
  }
}

///@brief  Calculates the rise/run slope along the maximum gradient on a fitted surface over a 3x3 be neighbourhood in the manner of Horn 1981
///@return Rise/run slope
template<class T>
static inline double terrain_slope_riserun(const Array2D<T> &elevations, const int x, const int y, const CellSize cell, const float zscale){
  const auto tsv = terrain_setup(elevations,x,y,zscale);

  //See p. 18 of Horn (1981)
  double dzdx = ( (tsv.c+2*tsv.f+tsv.i) - (tsv.a+2*tsv.d+tsv.g) ) / 8 / cell.x;
  double dzdy = ( (tsv.g+2*tsv.h+tsv.i) - (tsv.a+2*tsv.b+tsv.c) ) / 8 / cell.y;

  //The above fits are surface to a 3x3 neighbour hood. This returns the slope
  //along the direction of maximum gradient.
  return sqrt(dzdx*dzdx+dzdy*dzdy);
}

template<class T>
static inline double terrain_curvature(const Array2D<T> &elevations, const int x, const int y, const CellSize cell, const float zscale){
  const auto tscv = terrain_curvature_setup(elevations,x,y,cell,zscale);

  return (-2*(tscv.D+tscv.E)*100);
}

template<class T>
static inline double terrain_planform_curvature(const Array2D<T> &elevations, const int x, const int y, const CellSize cell, const float zscale){
  const auto p = terrain_curvature_setup(elevations,x,y,cell,zscale);

  if(p.G==0 && p.H==0){
    return 0;
  } else {
    return (-2*(p.D*p.H*p.H+p.E*p.G*p.G-p.F*p.G*p.H)/(p.G*p.G+p.H*p.H)*100);
  }
}

template<class T>
static inline double terrain_profile_curvature(const Array2D<T> &elevations, const int x, const int y, const CellSize cell, const float zscale){
  const auto p = terrain_curvature_setup(elevations,x,y,cell,zscale);

  if(p.G==0 && p.H==0){
    return 0;
  } else {
    return (2*(p.D*p.G*p.G+p.E*p.H*p.H+p.F*p.G*p.H)/(p.G*p.G+p.H*p.H)*100);
  }
}

template<class T>
static inline double terrain_slope_percent(const Array2D<T> &elevations, const int x, const int y, const CellSize cell, const float zscale){
  return terrain_slope_riserun(elevations,x,y,cell,zscale)*100;
}

template<class T>
static inline double terrain_slope_radian(const Array2D<T> &elevations, const int x, const int y, const CellSize cell, const float zscale){
  return std::atan(terrain_slope_riserun(elevations,x,y,cell,zscale));
}

template<class T>
static inline double terrain_slope_degree(const Array2D<T> &elevations, const int x, const int y, const CellSize cell, const float zscale){
  return std::atan(terrain_slope_riserun(elevations,x,y,cell,zscale))*180/M_PI;
}



/**
  @brief  Calculate a variety of terrain attributes
  @author Richard Barnes (rbarnes@umn.edu), Burrough (1998)

  This calculates a variety of terrain attributes according
  to the work of Burrough 1998's "Principles of Geographical
  Information Systems" (p. 190). This function calls
  d8_terrain_attrib_helper to calculate the actual attributes.
  This function may perform some post-processing (such as on
  slope), but it's purpose is essentially to just scan the grid
  and pass off the work to d8_terrain_attrib_helper().

  Possible attribute values are
  <ul>
    <li>TATTRIB_CURVATURE</li>
    <li>TATTRIB_PLANFORM_CURVATURE</li>
    <li>TATTRIB_PROFILE_CURVATURE</li>
    <li>TATTRIB_ASPECT</li>
    <li>TATTRIB_SLOPE_RISERUN</li>
    <li>TATTRIB_SLOPE_PERCENT</li>
    <li>TATTRIB_SLOPE_RADIAN</li>
    <li>TATTRIB_SLOPE_DEGREE</li>
  </ul>

  @param[in]  func         The attribute function to be used
  @param[in]  &elevations  An elevation grid
  @param[in]  cell        Dimensions of a cell, in the units of the elevations
  @param[in]  zscale       Value by which to scale elevation
  @param[in]  cell         Dimensions of a cell, in the units of the elevations
  @param[out] &output      A grid to hold the results

  @post \p output takes the dimensions of \p elevations
*/
template<class F, class T>
static inline void terrain_processor(F func, const Array2D<T> &elevations, const CellSize cell, const float zscale, Array2D<float> &output){
  if(cell.x!=cell.y){
    RDLOG_WARN<<"Cell X and Y dimensions are not equal!";
  }

  output.resize(elevations);
  output.set_no_data(std::numeric_limits<float>::quiet_NaN()); //No attribute can take this value
  ProgressBar progress;

  progress.start(elevations.size());
  #pragma omp parallel for
  for(int y=0;y<elevations.height();y++){
    progress.update(y*elevations.width());
    for(int x=0;x<elevations.width();x++)
      if(elevations.is_no_data(x,y)){
        output(x,y) = output.no_data();
      } else {
        output(x,y) = func(elevations,x,y,cell,zscale);
      }
  }
  RDLOG_TIME_USE<<"Wall-time = "<<progress.stop();
}



/**
  @brief  Calculates the slope as rise/run
  @author Richard Barnes (rbarnes@umn.edu), Horn (1981)

  Calculates the slope using Horn 1981, as per Burrough 1998's
  "Principles of Geographical Information Systems" (p. 190)

  @param[in]  &elevations   An elevation grid
  @param[out] &slopes       A slope grid
  @param[in]   cell        Dimensions of a cell, in the units of the elevations
  @param[in]   zscale       DEM is scaled by this factor prior to calculation
*/
template<class T>
void ta_slope_riserun(
  const Array2D<T> &elevations,
  Array2D<float>   &slopes,
  const CellSize cell,
  const float zscale = 1.0f
){
  RDLOG_ALG_NAME<<"Slope calculation (rise/run)";
  RDLOG_CITATION<<"Horn, B.K.P., 1981. Hill shading and the reflectance map. Proceedings of the IEEE 69, 14–47. doi:10.1109/PROC.1981.11918";
  terrain_processor(terrain_slope_riserun<T>, elevations, cell, zscale, slopes);
}

/**
  @brief  Calculates the slope as percentage
  @author Richard Barnes (rbarnes@umn.edu), Horn (1981)

  Calculates the slope using Horn 1981, as per Burrough 1998's
  "Principles of Geographical Information Systems" (p. 190)

  @param[in]  &elevations   An elevation grid
  @param[out] &slopes       A slope grid
  @param[in]   cell        Dimensions of a cell, in the units of the elevations
  @param[in]   zscale       DEM is scaled by this factor prior to calculation
*/
template<class T>
void ta_slope_percentage(
  const Array2D<T> &elevations,
  Array2D<float>   &slopes,
  const CellSize cell,
  const float zscale = 1.0f
){
  RDLOG_ALG_NAME<<"Slope calculation (percentage)";
  RDLOG_CITATION<<"Horn, B.K.P., 1981. Hill shading and the reflectance map. Proceedings of the IEEE 69, 14–47. doi:10.1109/PROC.1981.11918";
  terrain_processor(terrain_slope_percent<T>, elevations, cell, zscale, slopes);
}

/**
  @brief  Calculates the slope as degrees
  @author Richard Barnes (rbarnes@umn.edu), Horn (1981)

  Calculates the slope using Horn 1981, as per Burrough 1998's
  "Principles of Geographical Information Systems" (p. 190)

  @param[in]  &elevations   An elevation grid
  @param[out] &slopes       A slope grid
  @param[in]   cell        Dimensions of a cell, in the units of the elevations
  @param[in]   zscale       DEM is scaled by this factor prior to calculation
*/
template<class T>
void ta_slope_degrees(
  const Array2D<T> &elevations,
  Array2D<float>   &slopes,
  const CellSize cell,
  const float zscale = 1.0f
){
  RDLOG_ALG_NAME<<"Slope calculation (degrees)";
  RDLOG_CITATION<<"Horn, B.K.P., 1981. Hill shading and the reflectance map. Proceedings of the IEEE 69, 14–47. doi:10.1109/PROC.1981.11918";
  terrain_processor(terrain_slope_degree<T>, elevations, cell, zscale, slopes);
}

/**
  @brief  Calculates the slope as radians
  @author Richard Barnes (rbarnes@umn.edu), Horn (1981)

  Calculates the slope using Horn 1981, as per Burrough 1998's
  "Principles of Geographical Information Systems" (p. 190)

  @param[in]  &elevations   An elevation grid
  @param[out] &slopes       A slope grid
  @param[in]   cell        Dimensions of a cell, in the units of the elevations
  @param[in]   zscale       DEM is scaled by this factor prior to calculation
*/
template<class T>
void ta_slope_radians(
  const Array2D<T> &elevations,
  Array2D<float>   &slopes,
  const CellSize cell,
  const float zscale = 1.0f
){
  RDLOG_ALG_NAME<<"Slope calculation (radians)";
  RDLOG_CITATION<<"Horn, B.K.P., 1981. Hill shading and the reflectance map. Proceedings of the IEEE 69, 14–47. doi:10.1109/PROC.1981.11918";
  terrain_processor(terrain_slope_radian<T>, elevations, cell, zscale, slopes);
}

/**
  @brief  Calculates the terrain aspect
  @author Richard Barnes (rbarnes@umn.edu), Horn (1981)

  Calculates the aspect per Horn 1981, as described by Burrough 1998's
  "Principles of Geographical Information Systems" (p. 190) The value return is
  in Degrees.

  @param[in]  &elevations   An elevation grid
  @param[out] &aspects      An aspect grid
  @param[in]   cell        Dimensions of a cell, in the units of the elevations
  @param[in]   zscale       DEM is scaled by this factor prior to calculation
*/
template<class T>
void ta_aspect(
  const Array2D<T> &elevations,
  Array2D<float>   &aspects,
  const CellSize cell,
  const float zscale = 1.0f
){
  RDLOG_ALG_NAME<<"Aspect attribute calculation";
  RDLOG_CITATION<<"Horn, B.K.P., 1981. Hill shading and the reflectance map. Proceedings of the IEEE 69, 14–47. doi:10.1109/PROC.1981.11918";
  terrain_processor(terrain_aspect<T>, elevations, cell, zscale, aspects);
}

/**
  @brief  Calculates the terrain curvature per Zevenbergen and Thorne 1987
  @author Richard Barnes (rbarnes@umn.edu), Horn (1981)

  Calculates the curvature per Zevenbergen and Thorne 1987, as described by
  Burrough 1998's "Principles of Geographical Information Systems" (p. 190)

  @param[in]  &elevations   An elevation grid
  @param[out] &curvatures   A curvature grid
  @param[in]   cell        Dimensions of a cell, in the units of the elevations
  @param[in]   zscale       DEM is scaled by this factor prior to calculation
*/
template<class T>
void ta_curvature(
  const Array2D<T> &elevations,
  Array2D<float>   &curvatures,
  const CellSize cell,
  const float zscale = 1.0f
){
  RDLOG_ALG_NAME<<"Curvature attribute calculation";
  RDLOG_CITATION<<"Zevenbergen, L.W., Thorne, C.R., 1987. Quantitative analysis of land surface topography. Earth surface processes and landforms 12, 47–56.";
  terrain_processor(terrain_curvature<T>, elevations, cell, zscale, curvatures);
}


/**
  @brief  Calculates the terrain planform curvature per Zevenbergen and Thorne 1987
  @author Richard Barnes (rbarnes@umn.edu), Horn (1981)

  Calculates the curvature per Zevenbergen and Thorne 1987, as described by
  Burrough 1998's "Principles of Geographical Information Systems" (p. 190)

  @param[in]  &elevations          An elevation grid
  @param[out] &planform_curvatures A planform curvature grid
  @param[in]   cell        Dimensions of a cell, in the units of the elevations
  @param[in]   zscale       DEM is scaled by this factor prior to calculation
*/
template<class T>
void ta_planform_curvature(
  const Array2D<T> &elevations,
  Array2D<float>   &planform_curvatures,
  const CellSize cell,
  const float zscale = 1.0f
){
  RDLOG_ALG_NAME<<"Planform curvature attribute calculation";
  RDLOG_CITATION<<"Zevenbergen, L.W., Thorne, C.R., 1987. Quantitative analysis of land surface topography. Earth surface processes and landforms 12, 47–56.";
  terrain_processor(terrain_planform_curvature<T>, elevations, cell, zscale, planform_curvatures);
}

/**
  @brief  Calculates the terrain profile curvature per Zevenbergen and Thorne 1987
  @author Richard Barnes (rbarnes@umn.edu), Horn (1981)

  Calculates the curvature per Zevenbergen and Thorne 1987, as described by
  Burrough 1998's "Principles of Geographical Information Systems" (p. 190)

  @param[in]  &elevations         An elevation grid
  @param[out] &profile_curvatures A profile curvature grid
  @param[in]   cell        Dimensions of a cell, in the units of the elevations
  @param[in]   zscale       DEM is scaled by this factor prior to calculation
*/
template<class T>
void ta_profile_curvature(
  const Array2D<T> &elevations,
  Array2D<float>   &profile_curvatures,
  const CellSize cell,
  const float zscale = 1.0f
){
  RDLOG_ALG_NAME<<"Profile curvature attribute calculation";
  RDLOG_CITATION<<"Zevenbergen, L.W., Thorne, C.R., 1987. Quantitative analysis of land surface topography. Earth surface processes and landforms 12, 47–56.";
  terrain_processor(terrain_profile_curvature<T>, elevations, cell, zscale, profile_curvatures);
}

}
