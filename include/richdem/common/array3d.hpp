/**
  @file
  @brief Defines a 3D array object with convenient methods for working raster
         data where information about neighbours needs to be stored and
         processed

  Richard Barnes (rbarnes@umn.edu), 2018
*/

#pragma once

#include <vector>
#include <iostream>
#include <fstream>
#include <iomanip>
#include <cassert>
#include <algorithm>
#include <typeinfo>
#include <stdexcept>
#include <limits>
#include <richdem/common/array2d.hpp>
#include <richdem/common/logger.hpp>
#include <richdem/common/constants.hpp>
#include <richdem/common/managed_vector.hpp>


namespace richdem {

template<typename> class Array2D;

/**
  @brief  Class to hold and 2D rasters with neighbour information
  @author Richard Barnes (rbarnes@umn.edu)

  Array3D manages a two-dimensional raster dataset with information about
  neighbours.

  Array3D implements two addressing schemes: "xyn" and "i". All methods are
  available in each scheme; users may use whichever is convenient. The xyn-
  scheme accesses raster cells by their xyn-coordinates. The i-scheme accesses
  cells by their address in a flat array. Internally, xyn-addresses are
  converted to i-addresses. i-addressing is frequently faster because it reduces
  the space needed to store coordinates and requires no addressing mathematics;
  however, xyn-addressing may be more intuitive. It is suggested to develop
  algorithms using xyn-addressing and then convert them to i-addressing if
  additional speed is desired. The results of the two versions can then be
  compared against each other to verify that using i-addressing has not
  introduced any errors.
*/
template<class T>
class Array3D {
 public:
  //Using uint32_t for i-addressing allows for rasters of ~65535^2. These
  //dimensions fit easily within an int32_t xy-address.
  typedef int32_t     xy_t;         ///< xy-addressing data type
  typedef std::size_t i_t;          ///< i-addressing data type
  typedef uint8_t     n_t;          ///< neighbour addressing data type

  static const i_t NO_I = std::numeric_limits<i_t>::max(); //TODO: What is this?

 private:
  template<typename> friend class Array2D;
  template<typename> friend class Array3D;

  ManagedVector<T> data;            ///< Holds the raster data in a 1D array
                                    ///< this improves caching versus a 2D array

  T   no_data_value = -1;                   ///< NoData value of the raster
  xy_t view_width  = 0;              ///< Height of raster in cells
  xy_t view_height = 0;              ///< Width of raster in cells

 public:
  Array3D() = default;

  /**
    @brief Creates a raster of the specified dimensions

    @param[in] width   Width of the raster
    @param[in] height  Height of the raster
    @param[in] val     Initial value of all the raster's cells. Defaults to the
                       Array3D template type's default value
  */
  Array3D(xy_t width, xy_t height, const T& val = T()) : Array3D() {
    resize(width,height,val);
  }

  /**
    @brief Wraps a flat array in an Array3D object.

    Wraps a flat array in an Array3D object. The Array3D does not take ownership
    of the data.

    @param[in] data0   Pointer to data to wrap
    @param[in] width   Width of the data
    @param[in] height  Height of the data
  */
  Array3D(T *data0, const xy_t width, const xy_t height) : Array3D() {
    data        = ManagedVector<T>(data0, (i_t)9*(i_t)width*(i_t)height);
    view_width  = width;
    view_height = height;
  }

  /**
    @brief Create a raster with the same dimensions as another
           raster. No data is copied between the two.

    @param[in] other   Raster whose dimensions should be copied
    @param[in] val     Initial value of all the raster's cells.
  */
  template<class U>
  Array3D(const Array3D<U> &other, const T& val=T()) : Array3D() {
    resize(other.width(), other.height(), val);
  }

  /**
    @brief Create a raster with the same dimensions as another
           raster. No data is copied between the two.

    @param[in] other   Raster whose dimensions should be copied
    @param[in] val     Initial value of all the raster's cells.
  */
  template<class U>
  Array3D(const Array2D<U> &other, const T& val=T()) : Array3D() {
    resize(other.width(), other.height(), val);
  }

  ///Returns a pointer to the internal data array
  T* get_data() { return data.data(); }

  ///@brief Number of cells in the DEM
  i_t size() const { return (i_t)view_width*(i_t)view_height; }

  ///Width of the raster
  xy_t width() const { return view_width; }

  ///Height of the raster
  xy_t height() const { return view_height; }

  ///Returns TRUE if no data is present in RAM
  bool empty() const { return data.empty(); }

  ///Returns the NoData value of the raster. Cells equal to this value sould
  ///generally not be used in calculations. But note that the is_no_data() method
  ///is a much better choice for testing whether a cell is NoData or not.
  T no_data() const { return no_data_value; }

  //TODO
  inline i_t i0() const {
    return (i_t)0;
  }

  /**
    @brief Convert from x,y coordinates to index coordinates

    @param[in]  x   X-coordinate to convert
    @param[in]  y   Y-coordinate to convert

    @return Returns the index coordinate i of (x,y)
  */
  inline i_t xy_to_i(xy_t x, xy_t y, n_t n) const {
    assert(0<=n && n<=9);
    return (i_t)y*9*(i_t)view_width+9*(i_t)x+n;
  }

  /**
    @brief Determine if two rasters are equivalent based on dimensions,
           NoData value, and their data
  */
  bool operator==(const Array3D<T> &o) const {
    if(width()!=o.width() || height()!=o.height()){
      return false;
    }
    for(unsigned int i=0;i<o.data.size();i++)
      if(data[i]!=o.data[i]){
        return false;
      }
    return true;
  }

  /**
    @brief Whether or not a cell is NoData using x,y coordinates

    @param[in]  x   X-coordinate of cell to test
    @param[in]  y   Y-coordinate of cell to test

    @return Returns TRUE if the cell is NoData
  */
  inline bool is_no_data(xy_t x, xy_t y) const {
    assert(0<=x && x<view_width);
    assert(0<=y && y<view_height);
    return operator()(x,y,0)==no_data_value;
  }

  /**
    @brief Whether or not a cell is NoData using i coordinates

    @param[in]  i   i-coordinate of cell to test

    @return Returns TRUE if the cell is NoData
  */
  inline bool is_no_data(i_t i) const {
    assert(0<=i && i<size());
    return get_in(i,0)==no_data_value;
  }

  /**
    @brief Test whether a cell lies within the boundaries of the raster

    @param[in]  x   X-coordinate of cell to test
    @param[in]  y   Y-coordinate of cell to test

    @return TRUE if cell lies within the raster
  */
  inline bool in_grid(xy_t x, xy_t y) const {
    return 0<=x && x<view_width && 0<=y && y<view_height;
  }

  /*
    @brief Test whether a cell lies within the boundaries of the raster.

    Obviously this bears some difference from `in_grid(x,y)`.

    @param[in]  i   i-coordinate of cell to test

    @return TRUE if cell lies within the raster
  */
  // bool in_grid(i_t i) const {
  //   return 0<=i && i<size();
  // }

  /**
    @brief Sets the NoData value of the raster

    @param[in]   ndval    Value to change NoData to
  */
  void set_no_data(const T &ndval){
    no_data_value = ndval;
  }

  /**
    @brief Sets all of the raster's cells to 'val'

    @param[in]   val      Value to change the cells to
  */
  void set_all(const T val){
    for(i_t i=0;i<data.size();i++)
      data[i] = val;
  }

  /**
    @brief Resize the raster. Note: this clears all the raster's data.

    @param[in]   width0    New width of the raster
    @param[in]   height0   New height of the raster
    @param[in]   val0      Value to set all the cells to. Defaults to the
                          raster's template type default value
  */
  void resize(const xy_t width0, const xy_t height0, const T& val0 = T()){
    data.resize((i_t)9*(i_t)width0*(i_t)height0);

    view_width  = width0;
    view_height = height0;

    set_all(val0);
  }

  /*
    @brief Resize a raster to copy another raster's dimensions. Copy properies.

    @param[in]   other    Raster to match sizes with
    @param[in]   val      Value to set all the cells to. Defaults to the
                          raster's template type default value
  */
  template<class U>
  void resize(const Array3D<U> &other, const T& val = T()){
    resize(other.width(), other.height(), val);
  }

  /**
    @brief Return cell value based on x,y coordinates

    @param[in]   x    X-coordinate of cell whose data should be fetched.
    @param[in]   y    Y-coordinate of cell whose data should be fetched.

    @return The value of the cell identified by x,y
  */
  T& operator()(xy_t x, xy_t y, n_t n){
    assert(x>=0);
    assert(y>=0);
    assert(n>=0);
    assert(x<width());
    assert(y<height());
    assert(n<9);
    return data[xy_to_i(x,y,n)];
  }

  /**
    @brief Return cell value based on x,y coordinates

    @param[in]   x    X-coordinate of cell whose data should be fetched.
    @param[in]   y    Y-coordinate of cell whose data should be fetched.

    @return The value of the cell identified by x,y
  */
  T operator()(xy_t x, xy_t y, n_t n) const {
    assert(x>=0);
    assert(y>=0);
    assert(n>=0);
    assert(x<width());
    assert(y<height());
    assert(n<9);
    return data[xy_to_i(x,y,n)];
  }

  T get_in(i_t i, n_t n) const {
    assert(0<=i);
    assert(i<size());
    assert(0<=n);
    assert(n<9);
    return data[9*i+n];
  }

  T& get_in(i_t i, n_t n){
    assert(0<=i);
    assert(i<size());
    assert(0<=n);
    assert(n<9);
    return data[9*i+n];
  }

  ///Clears all raster data from RAM
  void clear(){
    data = ManagedVector<T>();
  }

  //TODO
  inline bool owned() const {
    return data.owned();
  }
};

}
