/**
  @file
  @brief Defines a 2D array object with many convenient methods for working with
         gridded data.

  Array2D knows only about cells, dimensions, and an optional NoData value. It
  deliberately knows nothing about files, projections, or geotransforms: see
  `richdem/io/raster.hpp` for reading, writing, and georeferencing.

  Richard Barnes (rbarnes@umn.edu), 2015
*/
#pragma once

#include <richdem/common/array3d.hpp>
#include <richdem/common/logger.hpp>
#include <richdem/common/constants.hpp>
#include <richdem/common/managed_vector.hpp>

#ifdef RICHDEM_USE_BOOST_SERIALIZATION
#include <boost/archive/binary_oarchive.hpp>
#include <boost/archive/binary_iarchive.hpp>
#include <boost/serialization/array.hpp>
#include <boost/serialization/vector.hpp>
#endif

#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

namespace richdem {

template<typename> class Array3D;

/**
  @brief  Class to hold and manipulate 2D gridded data
  @author Richard Barnes (rbarnes@umn.edu)

  Array2D either owns its cells or wraps memory belonging to someone else (such
  as a NumPy array). The cells are always contiguous and in row-major order.

  Array2D implements two addressing schemes: "xy" and "i". All methods are
  available in each scheme; users may use whichever is convenient. The xy-scheme
  accesses raster cells by their xy-coordinates. The i-scheme accesses cells by
  their address in a flat array. Internally, xy-addresses are converted to
  i-addresses. i-addressing is frequently faster because it reduces the space
  needed to store coordinates and requires no addressing mathematics; however,
  xy-addressing may be more intuitive. It is suggested to develop algorithms
  using xy-addressing and then convert them to i-addressing if additional speed
  is desired. The results of the two versions can then be compared against each
  other to verify that using i-addressing has not introduced any errors.
*/
template<class T>
class Array2D {
 public:
  //Using uint32_t for i-addressing allows for rasters of ~65535^2. These
  //dimensions fit easily within an int32_t xy-address.
  typedef int32_t  xy_t;            ///< xy-addressing data type
  typedef uint32_t i_t;             ///< i-addressing data type

  static const i_t NO_I = std::numeric_limits<i_t>::max(); //TODO: What is this?

 protected:
  template<typename> friend class Array2D;
  template<typename> friend class Array3D;

  std::array<int, 9> _nshift;       ///< Offset to neighbouring cells;

  ManagedVector<T> _data;            ///< Holds the raster data in a 1D array
                                    ///< this improves caching versus a 2D array

  T no_data_value = -1;                    ///< NoData value of the raster
  bool has_no_data_value = true;           ///< If false, every cell contains data

  xy_t view_width  = 0;              ///< Width of raster in cells
  xy_t view_height = 0;              ///< Height of raster in cells

  #ifdef RICHDEM_USE_BOOST_SERIALIZATION
    friend class boost::serialization::access;
    // When the class Archive corresponds to an output archive, the
    // & operator is defined similar to <<.  Likewise, when the class Archive
    // is a type of input archive the & operator is defined similar to >>.
    template<class Archive>
    void serialize(Archive & ar, const unsigned int version){
      ar & _nshift;
      ar & _data;
      ar & no_data_value;
      ar & has_no_data_value;
      ar & view_width;
      ar & view_height;
    };
  #endif

 public:
  Array2D() = default;

  /**
    @brief Creates a raster of the specified dimensions

    @param[in] width   Width of the raster
    @param[in] height  Height of the raster
    @param[in] val     Initial value of all the raster's cells. Defaults to the
                       Array2D template type's default value
  */
  Array2D(xy_t width, xy_t height, const T& val = T()) : Array2D() {
    resize(width,height,val);
  }

  /**
    @brief Creates a raster from a nested initializer list

    @param[in] values The raster

    @example
      Array2D<int> x = {{1,2,3},{4,5,6}}
  */
  Array2D(std::initializer_list<std::initializer_list<T>> values) {
    const size_t height = values.size();
    const size_t width = values.begin()->size();
    for(const auto &x: values){
      if(x.size()!=width){
        throw std::runtime_error("All rows of the array must be the same width!");
      }
    }

    resize(width, height);

    size_t x=0;
    size_t y=0;
    for(const auto &row: values){
      x=0;
      for(const auto &col: row){
        operator()(x,y) = col;
        x++;
      }
      y++;
    }
    (void)height; //Suppress unused variable warning with NDEBUG
    assert(y==height);
  }

  /**
    @brief Wraps a flat array in an Array2D object.

    Wraps a flat array in an Array2D object. The Array2D does not take ownership
    of the data.

    @param[in] data0   Pointer to data to wrap
    @param[in] width   Width of the data
    @param[in] height  Height of the data
  */
  Array2D(T *data0, const xy_t width, const xy_t height) : Array2D() {
    assert(width>0);
    assert(height>0);
    assert(width<=std::numeric_limits<xy_t>::max()-2);
    _data       = ManagedVector<T>(data0, (uint64_t)width*(uint64_t)height);
    view_width  = width;
    view_height = height;
    _nshift     = {{0,-1,-width-1,-width,-width+1,1,width+1,width,width-1}};
  }

  /**
    @brief Create a raster with the same dimensions as another
           raster. No data is copied between the two.

    @deprecated Use make_from_template instead.

    @param[in] other   Raster whose dimensions should be copied
    @param[in] val     Initial value of all the raster's cells.
  */
  template<class U>
  Array2D(const Array2D<U> &other, const T& val=T()) : Array2D() {
    resize(other.width(), other.height(), val);
  }

  /**
    @brief Create a raster with the same dimensions as another
           raster. No data is copied between the two.

    @param[in] other   Raster whose dimensions should be copied
    @param[in] val     Initial value of all the raster's cells.
  */
  template<class U>
  static Array2D<T> make_from_template(const Array2D<U> &other, const T& val=T()){
    Array2D newarr;
    newarr.resize(other.width(), other.height(), val);
    return newarr;
  }

  /**
    @brief Create a raster with the same dimensions as another
           raster. No data is copied between the two.

    @param[in] other   Raster whose dimensions should be copied
    @param[in] val     Initial value of all the raster's cells.
  */
  template<class U>
  Array2D(const Array3D<U> &other, const T& val=T()) : Array2D() {
    resize(other.width(), other.height(), val);
  }

  ///Returns a pointer to the internal data array
  T*       data()       { return _data.data(); }
  ///Returns a constant pointer to the internal data array
  const T* data() const { return _data.data(); }

  ///@brief Number of cells in the DEM
  i_t size() const { return (i_t)view_width*(i_t)view_height; }

  ///Width of the raster
  xy_t width() const { return view_width; }

  ///Height of the raster
  xy_t height() const { return view_height; }

  ///Returns TRUE if no data is present in RAM
  bool empty() const { return _data.empty(); }

  ///Returns the NoData value of the raster. Cells equal to this value sould
  ///generally not be used in calculations. But note that the is_no_data() method
  ///is a much better choice for testing whether a cell is NoData or not.
  ///
  ///The returned value is meaningless if has_no_data() is FALSE.
  T no_data() const { return no_data_value; }

  ///Returns TRUE if the raster has a value which marks cells without data
  bool has_no_data() const { return has_no_data_value; }

  ///Returns TRUE if \p val marks a cell without data. NaN is a valid NoData
  ///value, even though NaN never compares equal to itself.
  inline bool is_no_data_value(const T val) const {
    if constexpr(std::is_floating_point_v<T>){
      return has_no_data_value && (val==no_data_value || (std::isnan(no_data_value) && std::isnan(val)));
    } else {
      return has_no_data_value && val==no_data_value;
    }
  }

  ///Finds the minimum value of the raster, ignoring NoData cells
  T min() const {
    T minval = std::numeric_limits<T>::max();
    for(unsigned int i=0;i<size();i++){
      if(is_no_data(i)){
        continue;
      }
      minval = std::min(minval,_data[i]);
    }
    return minval;
  }

  ///Finds the maximum value of the raster, ignoring NoData cells
  T max() const {
    T maxval = std::numeric_limits<T>::lowest();
    for(unsigned int i=0;i<size();i++){
      if(is_no_data(i)){
        continue;
      }
      maxval = std::max(maxval,_data[i]);
    }
    return maxval;
  }

  /**
    @brief Replace one cell value with another throughout the raster. Can
           operate on NoData cells.

    @param[in] oldval   Value to be replaced
    @param[in] newval   Value to replace 'oldval' with
  */
  void replace(const T oldval, const T newval){
    for(unsigned int i=0;i<size();i++)
      if(_data[i]==oldval){
        _data[i] = newval;
      }
  }

  /**
    @brief Counts the number of occurrences of a particular value in the raster.
           Can operate on NoData cells.

    @param[in] val   Value to be be counted

    @return The number of times 'val' appears in the raster. Will be 0 if raster
            is not loaded in RAM.
  */
  i_t countval(const T val) const {
    i_t count=0;
    for(unsigned int i=0;i<size();i++)
      if(_data[i]==val){
        count++;
      }
    return count;
  }

  //TODO
  inline i_t i0() const {
    return (i_t)0;
  }

  /**
    @brief Convert from index coordinates to x,y coordinates

    @param[in]  i   Index coordinate
    @param[out] x   X-coordinate of i
    @param[out] y   Y-coordinate of i
  */
  std::pair<xy_t, xy_t> i_to_xy(const i_t i) const {
    assert(0<=i);
    assert(i<view_width * view_height);
    return {i%view_width, i/view_width};
  }

  /**
    @brief Convert from x,y coordinates to index coordinates

    @param[in]  x   X-coordinate to convert
    @param[in]  y   Y-coordinate to convert

    @return Returns the index coordinate i of (x,y)
  */
  inline i_t xy_to_i(xy_t x, xy_t y) const {
    assert(0<=x && x<view_width && 0<=y && y<view_height);
    return (i_t)y*(i_t)view_width+(i_t)x;
  }

  /**
    @brief Given a cell identified by an i-coordinate, return the i-coordinate
           of the neighbour identified by dx,dy

    @param[in]  i   i-coordinate of cell whose neighbour needs to be identified
    @param[in] dx   x-displacement of the neighbour from i
    @param[in] dy   y-displacement of the neighbour from i

    @return i-coordinate of the neighbour. Usually referred to as 'ni'
  */
  i_t n_to_i(i_t i, xy_t dx, xy_t dy) const {
    int32_t x=i%view_width+dx;
    int32_t y=i/view_width+dy;
    if(x<0 || y<0 || x>=view_width || y>=view_height){
      return NO_I;
    }
    return xy_to_i(x,y);
  }

  /**
    @brief Given a cell identified by an i-coordinate, return the i-coordinate
           of the neighbour identified by n

    @param[in]  i   i-coordinate of cell whose neighbour needs to be identified
    @param[in]  n   Neighbour to be identified (D8 system)

    @return i-coordinate of the neighbour. Usually referred to as 'ni'
  */
  i_t get_n(i_t i, uint8_t n) const {
    assert(0<=n && n<=8);
    xy_t x = i%view_width+(xy_t)d8x[n];
    xy_t y = i/view_width+(xy_t)d8y[n];
    if(x<0 || y<0 || x>=view_width || y>=view_height){
      return NO_I;
    }
    return xy_to_i(x,y);
  }

  /**
    @brief Return the offset of the neighbour cell identified by n

    @param[in]  n   Neighbour for which offset should be retrieved (D8 system)

    @return Offset of the neighbour n
  */
  inline int nshift(const uint8_t n) const {
    assert(0<=n && n<=8);
    return _nshift[n];
  }

  /**
    @brief Determine if two rasters are equivalent based on dimensions,
           NoData value, and their data
  */
  bool operator==(const Array2D<T> &o) const {
    if(width()!=o.width() || height()!=o.height()){
      return false;
    }
    if(has_no_data_value!=o.has_no_data_value || (has_no_data_value && !is_no_data_value(o.no_data_value))){
      return false;
    }
    for(auto i=i0();i<o.size();i++)
      if(_data[i]!=o._data[i] && !(is_no_data(i) && o.is_no_data(i))){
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
    return is_no_data_value(_data[xy_to_i(x,y)]);
  }

  /**
    @brief Whether or not a cell is NoData using i coordinates

    @param[in]  i   i-coordinate of cell to test

    @return Returns TRUE if the cell is NoData
  */
  inline bool is_no_data(i_t i) const {
    assert(0<=i && i<size());
    return is_no_data_value(_data[i]);
  }

  /**
    @brief Whether or not a cell contains data using x,y coordinates

    @param[in]  x   X-coordinate of cell to test
    @param[in]  y   Y-coordinate of cell to test

    @return Returns TRUE if the cell contains data
  */
  inline bool is_data(xy_t x, xy_t y) const {
    assert(0<=x && x<view_width);
    assert(0<=y && y<view_height);
    return !is_no_data_value(_data[xy_to_i(x,y)]);
  }

  /**
    @brief Whether or not a cell contains data using i coordinates

    @param[in]  i   i-coordinate of cell to test

    @return Returns TRUE if the cell contains data
  */
  inline bool is_data(i_t i) const {
    assert(0<=i && i<size());
    return !is_no_data_value(_data[i]);
  }

  /**
    @brief Flips the raster from top to bottom
  */
  void flip_vert(){
    for(xy_t y=0;y<view_height/2;y++)
    for(xy_t x=0;x<view_width;x++)
      std::swap(_data[xy_to_i(x,y)], _data[xy_to_i(x,view_height-1-y)]);
  }

  /**
    @brief Flips the raster from side-to-side
  */
  void flip_horz(){
    for(xy_t y=0;y<view_height;y++){
      T *const row = _data.data()+xy_to_i(0,y);
      std::reverse(row, row+view_width);
    }
  }

  /**
    @brief Flips the raster about its diagonal axis, like a matrix tranpose.
  */
  void transpose(){
    const std::vector<T> old_data(_data.data(), _data.data()+size());
    for(xy_t y=0;y<view_height;y++)
    for(xy_t x=0;x<view_width;x++)
      _data[(i_t)x*(i_t)view_height+(i_t)y] = old_data[xy_to_i(x,y)];
    std::swap(view_width,view_height);
    _nshift = {{0,-1,-view_width-1,-view_width,-view_width+1,1,view_width+1,view_width,view_width-1}};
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
    @brief Test whether a cell lies on the boundary of the raster

    @param[in]  x   X-coordinate of cell to test
    @param[in]  y   X-coordinate of cell to test

    @return TRUE if cell lies on the raster's boundary
  */
  inline bool is_edge_cell(xy_t x, xy_t y) const {
    return x==0 || y==0 || x==view_width-1 || y==view_height-1;
  }

  ///@brief Determines whether an (x,y) pair is the top left of the DEM
  ///@return True, if the (x,y) pair is the top left of the DEM; otherwise, false
  bool is_top_left    (xy_t x, xy_t y) const { return x==0         && y==0;          }
  ///@brief Determines whether an (x,y) pair is the top right of the DEM
  ///@return True, if the (x,y) pair is the top right of the DEM; otherwise, false
  bool is_top_right   (xy_t x, xy_t y) const { return x==width()-1 && y==0;          }
  ///@brief Determines whether an (x,y) pair is the bottom left of the DEM
  ///@return True, if the (x,y) pair is the bottom left of the DEM; otherwise, false
  bool is_bottom_left (xy_t x, xy_t y) const { return x==0         && y==height()-1; }
  ///@brief Determines whether an (x,y) pair is the bottom right of the DEM
  ///@return True, if the (x,y) pair is the bottom right of the DEM; otherwise, false
  bool is_bottom_right(xy_t x, xy_t y) const { return x==width()-1 && y==height()-1; }

  ///@brief Determines whether an (x,y) pair is in the top row of the DEM
  ///@return True, if the (x,y) pair is in the top row of the DEM; otherwise, false
  bool is_top_row    (xy_t /*x*/, xy_t y) const { return y==0;          }
  ///@brief Determines whether an (x,y) pair is in the bottom row of the DEM
  ///@return True, if the (x,y) pair is in the bottom row of the DEM; otherwise, false
  bool is_bottom_row (xy_t /*x*/, xy_t y) const { return y==height()-1; }
  ///@brief Determines whether an (x,y) pair is in the left column of the DEM
  ///@return True, if the (x,y) pair is in the left column of the DEM; otherwise, false
  bool is_left_col   (xy_t x, xy_t /*y*/) const { return x==0;          }
  ///@brief Determines whether an (x,y) pair is in the right column of the DEM
  ///@return True, if the (x,y) pair is in the right column of the DEM; otherwise, false
  bool is_right_col  (xy_t x, xy_t /*y*/) const { return x==width()-1;  }

  /**
    @brief Test whether a cell lies on the boundary of the raster

    @param[in]  i   i-coordinate of cell to test

    @return TRUE if cell lies on the raster's boundary
  */
  bool is_edge_cell(i_t i) const {
    const auto [x, y] = i_to_xy(i);
    return is_edge_cell(x,y);
  }

  /**
    @brief Sets the NoData value of the raster

    @param[in]   ndval    Value to change NoData to
  */
  void set_no_data(const T &ndval){
    no_data_value     = ndval;
    has_no_data_value = true;
  }

  ///Declare that every cell of the raster contains data
  void clear_no_data(){
    has_no_data_value = false;
  }

  /**
    @brief Sets all of the raster's cells to 'val'

    @param[in]   val      Value to change the cells to
  */
  void set_all(const T val){
    for(i_t i=0;i<size();i++)
      _data[i] = val;
  }

  /**
    @brief Resize the raster. Note: this clears all the raster's data.

    @param[in]   width0    New width of the raster
    @param[in]   height0   New height of the raster
    @param[in]   val0      Value to set all the cells to. Defaults to the
                          raster's template type default value
  */
  void resize(const xy_t width0, const xy_t height0, const T& val0 = T()){
    assert(width0>=0);
    assert(height0>=0);
    assert(width0<=std::numeric_limits<xy_t>::max()-2);
    _data.resize((uint64_t)width0*(uint64_t)height0);

    _nshift     = {{0,-1,-width0-1,-width0,-width0+1,1,width0+1,width0,width0-1}};

    view_width  = width0;
    view_height = height0;

    set_all(val0);
  }

  /*
    @brief Resize a raster to copy another raster's dimensions.

    @param[in]   other    Raster to match sizes with
    @param[in]   val      Value to set all the cells to. Defaults to the
                          raster's template type default value
  */
  template<class U>
  void resize(const Array2D<U> &other, const T& val = T()){
    resize(other.width(), other.height(), val);
  }

  /**
    @brief Makes a raster larger and retains the raster's old data, similar to resize.

    Note: Using this command requires RAM equal to the sum of the old raster and
    the new raster. The old raster is placed in the upper-left of the new
    raster.

    @param[in] new_width  New width of the raster. Must be >= the old width.
    @param[in] new_height New height of the raster. Must be >= the old height.
    @param[in] val        Value to set the new cells to
  */
  void expand(uint64_t new_width, uint64_t new_height, const T val){
    RDLOG_DEBUG<<"Array2D::expand(width,height,val)";

    if(new_width==view_width && new_height==view_height){
      return;
    }
    if(!owned()){
      throw std::runtime_error("RichDEM can only expand memory it owns!");
    }

    if(new_width<view_width){
      throw std::runtime_error("expand(): new_width<view_width");
    }
    if(new_height<view_height){
      throw std::runtime_error("expand(): new_height<view_height");
    }

    auto old_width  = width();
    auto old_height = height();

    auto old_data = std::move(_data);   //This gets the pointer to the old data before it is replaced

    resize(new_width,new_height,val);

    for(xy_t y=0;y<old_height;y++)
    for(xy_t x=0;x<old_width;x++)
      _data[y*new_width+x] = old_data[y*old_width+x];
  }

  /**
    @brief Counts the number of cells which are not NoData.

    @return Returns the number of cells which are not NoData.
  */
  i_t num_data_cells() const {
    i_t count = 0;
    for(i_t i=0;i<size();i++)
      if(!is_no_data(i)){
        count++;
      }
    return count;
  }


  /**
    @brief Return cell value based on i-coordinate

    @param[in]   i    i-coordinate of cell whose data should be fetched.

    @return The value of the cell identified by 'i'
  */
  T& operator()(i_t i){
    assert(i<(i_t)view_width*view_height);
    return _data[i];
  }

  /**
    @brief Return cell value based on i-coordinate

    @param[in]   i    i-coordinate of cell whose data should be fetched.

    @return The value of the cell identified by 'i'
  */
  T operator()(i_t i) const {
    assert(i<(i_t)view_width*view_height);
    return _data[i];
  }

  /**
    @brief Return cell value based on x,y coordinates

    @param[in]   x    X-coordinate of cell whose data should be fetched.
    @param[in]   y    Y-coordinate of cell whose data should be fetched.

    @return The value of the cell identified by x,y
  */
  T& operator()(xy_t x, xy_t y){
    assert(x>=0);
    assert(y>=0);
    assert(x<width());
    assert(y<height());
    return _data[xy_to_i(x,y)];
  }

  /**
    @brief Return cell value based on x,y coordinates

    @param[in]   x    X-coordinate of cell whose data should be fetched.
    @param[in]   y    Y-coordinate of cell whose data should be fetched.

    @return The value of the cell identified by x,y
  */
  T operator()(xy_t x, xy_t y) const {
    assert(x>=0);
    assert(y>=0);
    assert(x<width());
    assert(y<height());
    return _data[xy_to_i(x,y)];
  }

  /**
    @brief Returns a copy of the top row of the raster

    @return A vector containing a copy of the top row of the raster
  */
  std::vector<T> top_row() const {
    return get_row_data(0);
  }

  /**
    @brief Returns a copy of the bottom row of the raster

    @return A vector containing a copy of the bottom row of the raster
  */
  std::vector<T> bottom_row() const {
    return get_row_data(view_height-1);
  }

  /**
    @brief Returns a copy of the left column of the raster

    Top to bottom is reoriented as left to right.

    @return A vector containing a copy of the left column of the raster
  */
  std::vector<T> left_column() const {
    return get_col_data(0);
  }

  /**
    @brief Returns a copy of the right column of the raster

    Top to bottom is reoriented as left to right.

    @return A vector containing a copy of the right column of the raster
  */
  std::vector<T> right_column() const {
    return get_col_data(view_width-1);
  }

  /**
    @brief Sets an entire row of a raster to a given value.

    @param[in]   y    The row to be set
    @param[in] val    The value to set the row to
  */
  void set_row(xy_t y, const T &val){
    for(xy_t x=0;x<view_width;x++)
      _data[xy_to_i(x,y)] = val;
  }

  /**
    @brief Sets an entire column of a raster to a given value.

    @param[in]   x    The column to be set
    @param[in] val    The value to set the column to
  */
  void set_col(xy_t x, const T &val){
    for(xy_t y=0;y<view_height;y++)
      _data[xy_to_i(x,y)] = val;
  }

  /**
    @brief Sets the edges of the array to a given value.

    @param[in] val    The value to set the edges to
  */
  void set_edges(const T &val){
    set_row(0,          val);
    set_row(height()-1, val);
    set_col(0,          val);
    set_col(width()-1,  val);
  }

  /**
    @brief Returns a copy of an arbitrary row of the raster

    @param[in]   y    The row to retrieve

    @return A vector containing a copy of the selected row
  */
  std::vector<T> get_row_data(xy_t y) const {
    return std::vector<T>(_data.data()+xy_to_i(0,y),_data.data()+xy_to_i(0,y)+view_width);
  }

  /**
    @brief Returns a copy of an arbitrary column of the raster

    @param[in]   x    The column to retrieve

    @return A vector containing a copy of the selected column
  */
  std::vector<T> get_col_data(xy_t x) const {
    std::vector<T> temp(view_height);
    for(xy_t y=0;y<view_height;y++)
      temp[y]=_data[xy_to_i(x,y)];
    return temp;
  }

  ///Clears all raster data from RAM
  void clear(){
    _data = ManagedVector<T>();
  }

  /**
    @brief Output a square of cells useful for determining raster orientation.

    This method prints out a square block of cells whose upper-left corner is
    the (integer-division) center of the raster.

    Stamps are only shown if the SHOW_STAMPS preprocessor variable is set.

    Since algorithms may have to flip rasters horizontally or vertically before
    manipulating them, it is important that all algorithms work on data in the
    same orientation. This method, used in testing, helps a user ensure that
    their algorithm is orientating data correctly.

    @param[in]  size   Output stamp will be size x size
    @param[in]  msg    Message to print prior to the stamp

  */
  void print_stamp(int size, std::string msg="") const {
    (void)size; // Suppress unused variable warning
    (void)msg; // Suppress unused variable warning
    #ifdef SHOW_STAMPS
      const xy_t sx = width()/2;
      const xy_t sy = height()/2;

      if(msg.size()>0){
        std::cout<<msg<<std::endl;
      }
      std::cout<<"Stamp at "<<sx<<","<<sy<<"\n";

      const xy_t sxmax = std::min(width(), sx+size);
      const xy_t symax = std::min(height(),sy+size);

      for(xy_t y=sy;y<symax;y++){
        for(xy_t x=sx;x<sxmax;x++)
          std::cout<<std::setw(5)<<std::setprecision(3)<<(int)_data[xy_to_i(x,y)]<<" ";
        std::cout<<"\n";
      }
    #endif
  }


  /**
    @brief Prints a square of cells centered at x,y. Useful for debugging.

    @param[in]    radius   Output stamp will be 2*radius x 2*radius
    @param[in]        x0   X-coordinate of block center
    @param[in]        y0   Y-coordinate of block center
    @param[in]     color   Print the (x,y) cell in colour?
    @param[in]       msg   Optional message to print above the block
    @param[in]    fwidth   Field width in which to print each array value
    @param[in] precision   Number of decimal digits to display
  */
  void print_block(const int radius, const xy_t x0, const xy_t y0, bool color=false, const std::string msg="", const int fwidth=5, const int precision=0) const {
    if(msg.size()!=0){
      std::cout<<msg<<std::endl;
    }

    xy_t xmin = std::max(0,x0-radius);
    xy_t ymin = std::max(0,y0-radius);
    xy_t xmax = std::min(width(),x0+radius);
    xy_t ymax = std::min(height(),y0+radius);

    for(xy_t y=ymin;y<ymax;y++){
      for(xy_t x=xmin;x<xmax;x++){
        if(color && x==x0 && y==y0){
          std::cout<<"\033[92m";
        }
        std::cout<<std::setw(fwidth)<<std::setprecision(precision)<<std::fixed;
        if(std::is_same<T, flowdir_t>::value){
          std::cout<<(int)_data[xy_to_i(x,y)]<<" ";
        } else {
          std::cout<<_data[xy_to_i(x,y)]<<" ";
        }
        if(color && x==x0 && y==y0){
          std::cout<<"\033[39m";
        }
      }
      std::cout<<std::endl;
    }
  }

  /**
    @brief Prints the entire array

    @param[in] msg       Optional message to print above the block
    @param[in] fwidth    Field width to print to
    @param[in] precision Precision (number of decimal digits) to print
  */
  void print_all(const std::string msg="", const int fwidth=5, const int precision=0) const {
    if(!msg.empty()){
      std::cerr<<msg<<std::endl;
    }

    for(xy_t y=0;y<height();y++){
      for(xy_t x=0;x<width();x++){
        std::cout<<std::setw(fwidth)<<std::setprecision(precision)<<std::fixed;
        if(std::is_same<T, flowdir_t>::value){
          std::cout<<(int)_data[xy_to_i(x,y)]<<" ";
        } else {
          std::cout<<_data[xy_to_i(x,y)]<<" ";
        }
      }
      std::cout<<std::endl;
    }
  }

  /**
    @brief Prints the entire array as flow directions

    @param[in] msg       Optional message to print above the block
    @param[in] fwidth    Field width to print to
    @param[in] precision Precision (number of decimal digits) to print
  */
  void print_all_flows(const std::string msg="", const int fwidth=5) const {
    if(!msg.empty()){
      std::cerr<<msg<<std::endl;
    }

    for(xy_t y=0;y<height();y++){
      for(xy_t x=0;x<width();x++){
        const auto dir = _data[xy_to_i(x,y)];
        std::cout<<std::setw(fwidth);
        if(0<=dir && dir<=8){
          std::cout<<(int)dir;
        } else {
          std::cout<<"?";
        }
      }
      std::cout<<std::endl;
    }
  }


  /**
    @brief Prints a square of cells centered at x,y indicating the index of each

    @param[in]    radius   Output stamp will be 2*radius x 2*radius
    @param[in]        x0   X-coordinate of block center
    @param[in]        y0   Y-coordinate of block center
    @param[in]     color   Print the (x,y) cell in colour?
    @param[in]       msg   Optional message to print above the block
    @param[in]    fwidth   Field width in which to print each array value
  */
  void print_block_indices(const int radius, const xy_t x0, const xy_t y0, bool color=false, const std::string msg="", const int fwidth=5) const {
    if(msg.size()!=0){
      std::cout<<msg<<std::endl;
    }

    xy_t xmin = std::max(0,x0-radius);
    xy_t ymin = std::max(0,y0-radius);
    xy_t xmax = std::min(width(),x0+radius);
    xy_t ymax = std::min(height(),y0+radius);

    for(xy_t y=ymin;y<ymax;y++){
      for(xy_t x=xmin;x<xmax;x++){
        if(color && x==x0 && y==y0){
          std::cout<<"\033[92m";
        }
        std::cout<<std::setw(fwidth)<<xy_to_i(x,y)<<" ";
        if(color && x==x0 && y==y0){
          std::cout<<"\033[39m";
        }
      }
      std::cout<<std::endl;
    }
  }

  /**
    @brief Prints the flat indices of the entire array

    @param[in]     msg   Optional message to print above the block
  */
  void print_all_indices(const std::string msg="") const {
    if(!msg.empty()){
      std::cout<<msg<<std::endl;
    }

    for(xy_t y=0;y<height();y++){
      for(xy_t x=0;x<width();x++)
        std::cout<<std::setw(5)<<xy_to_i(x,y)<<" ";
      std::cout<<std::endl;
    }
  }

  /**
    @brief Multiplies the entire array by a scalar

    @param[in]     x     Value to multiply array by
  */
  void scale(const double x) {
    for(i_t i=0;i<size();i++)
      if(!is_no_data(i)){
        _data[i] *= x;
      }
  }

  //TODO
  inline bool owned() const {
    return _data.owned();
  }
};

}
