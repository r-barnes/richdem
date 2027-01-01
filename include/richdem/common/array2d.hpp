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
#include <cstdint>
#include <initializer_list>
#include <limits>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

namespace richdem {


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
  //Dimensions and xy-addresses are int64_t so that arithmetic on them doesn't wrap and so
  //that bad values can be recognized. i-addresses are uint32_t, which saves memory and
  //allows for rasters of ~65535^2. check_dimensions() ensures that every cell has one.
  static constexpr uint32_t NO_I = std::numeric_limits<uint32_t>::max(); //TODO: What is this?

 protected:
  template<typename> friend class Array2D;

  std::array<int, 9> _nshift;       ///< Offset to neighbouring cells;

  ManagedVector<T> _data;            ///< Holds the raster data in a 1D array
                                    ///< this improves caching versus a 2D array

  T no_data_value = -1;                    ///< NoData value of the raster
  bool has_no_data_value = true;           ///< If false, every cell contains data

  int64_t view_width  = 0;              ///< Width of raster in cells
  int64_t view_height = 0;              ///< Height of raster in cells

  #ifdef RICHDEM_USE_BOOST_SERIALIZATION
    friend class boost::serialization::access;
    // When the class Archive corresponds to an output archive, the
    // & operator is defined similar to <<.  Likewise, when the class Archive
    // is a type of input archive the & operator is defined similar to >>.
    template<class Archive>
    void serialize(Archive & ar, const unsigned int /*version*/){
      ar & _nshift;
      ar & _data;
      ar & no_data_value;
      ar & has_no_data_value;
      //check_dimensions() ensures that 32 bits suffice. Using them keeps files made by
      //previous versions readable.
      auto width  = static_cast<int32_t>(view_width);
      auto height = static_cast<int32_t>(view_height);
      ar & width;
      ar & height;
      if constexpr(Archive::is_loading::value){
        if(check_dimensions(width, height)!=_data.size()){
          throw std::runtime_error("The dimensions of a saved raster don't match its data!");
        }
        set_dimensions(width, height);
      }
    };
  #endif

  ///Throws unless a raster of this size can be represented. Unlike an assertion,
  ///this applies to release builds as well.
  ///@return The number of cells in the raster
  static size_t check_dimensions(const int64_t width, const int64_t height){
    //Offsets to neighbouring cells, and the coordinates used by many algorithms, are
    //32-bit. The 2 leaves room for the offsets.
    constexpr int64_t max_dimension = std::numeric_limits<int32_t>::max()-2;
    //NO_I isn't the address of a cell
    constexpr int64_t max_cells     = std::numeric_limits<uint32_t>::max();

    const auto dims = [&](){ return std::to_string(width)+"x"+std::to_string(height); };

    if(width<0 || height<0){
      throw std::invalid_argument("The dimensions of a raster can't be negative! Got "+dims()+".");
    }
    if(width>max_dimension || height>max_dimension){
      throw std::invalid_argument("The dimensions of a raster can be at most "+std::to_string(max_dimension)+"! Got "+dims()+".");
    }
    //Can't overflow, given the above
    const int64_t cells = width*height;
    if(cells>max_cells){
      throw std::invalid_argument("A raster can have at most "+std::to_string(max_cells)+" cells! Got "+dims()+".");
    }
    return static_cast<size_t>(cells);
  }

  ///Sets the dimensions, which must have been checked, and what depends on them
  void set_dimensions(const int64_t width, const int64_t height){
    const int w = static_cast<int>(width);
    view_width  = width;
    view_height = height;
    _nshift     = {{0,-1,-w-1,-w,-w+1,1,w+1,w,w-1}};
  }

 public:
  Array2D() = default;

  /**
    @brief Creates a raster of the specified dimensions

    @param[in] width   Width of the raster
    @param[in] height  Height of the raster
    @param[in] val     Initial value of all the raster's cells. Defaults to the
                       Array2D template type's default value
  */
  Array2D(int64_t width, int64_t height, const T& val = T()) : Array2D() {
    resize(width,height,val);
  }

  /**
    @brief Creates a raster from a nested initializer list

    @param[in] values The raster

    @example
      Array2D<int> x = {{1,2,3},{4,5,6}}
  */
  Array2D(std::initializer_list<std::initializer_list<T>> values) {
    const auto height = static_cast<int64_t>(values.size());
    const auto width  = static_cast<int64_t>(values.begin()->size());
    for(const auto &x: values){
      if(static_cast<int64_t>(x.size())!=width){
        throw std::runtime_error("All rows of the array must be the same width!");
      }
    }

    resize(width, height);

    int64_t x=0;
    int64_t y=0;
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
  Array2D(T *data0, const int64_t width, const int64_t height) : Array2D() {
    const auto cells = check_dimensions(width, height);
    if(cells==0){
      throw std::invalid_argument("Wrapped data must have at least one cell!");
    }
    _data = ManagedVector<T>(data0, cells);
    set_dimensions(width, height);
  }

  /**
    @brief Create a raster with the same dimensions as another
           raster. No data is copied between the two.

    @param[in] other   Raster whose dimensions should be copied
    @param[in] val     Initial value of all the raster's cells.
  */
  template<class U>
  Array2D(const Array2D<U> &other, const T& val=T()) : Array2D() {
    resize(other.width(), other.height(), val);
  }

  ///Returns a pointer to the internal data array
  T*       data()       { return _data.data(); }
  ///Returns a constant pointer to the internal data array
  const T* data() const { return _data.data(); }

  ///@brief Number of cells in the DEM
  uint32_t size() const { return (uint32_t)view_width*(uint32_t)view_height; }

  ///Width of the raster
  int64_t width() const { return view_width; }

  ///Height of the raster
  int64_t height() const { return view_height; }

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

  ///Returns TRUE if the values are equal or are both NaN
  static bool same_value(const T a, const T b){
    if constexpr(std::is_floating_point_v<T>){
      return a==b || (std::isnan(a) && std::isnan(b));
    } else {
      return a==b;
    }
  }

  ///Returns TRUE if \p val marks a cell without data. NaN is a valid NoData
  ///value, even though NaN never compares equal to itself.
  inline bool is_no_data_value(const T val) const {
    return has_no_data_value && same_value(val, no_data_value);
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
      if(same_value(_data[i],oldval)){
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
  uint32_t countval(const T val) const {
    uint32_t count=0;
    for(unsigned int i=0;i<size();i++)
      if(same_value(_data[i],val)){
        count++;
      }
    return count;
  }

  //TODO
  inline uint32_t i0() const {
    return (uint32_t)0;
  }

  /**
    @brief Convert from index coordinates to x,y coordinates

    @param[in]  i   Index coordinate
    @param[out] x   X-coordinate of i
    @param[out] y   Y-coordinate of i
  */
  std::pair<int64_t, int64_t> i_to_xy(const uint32_t i) const {
    assert(0<=i);
    assert(i<view_width * view_height);
    //The width fits in 32 bits, for which division is faster
    const auto w = static_cast<uint32_t>(view_width);
    return {i%w, i/w};
  }

  /**
    @brief Convert from x,y coordinates to index coordinates

    @param[in]  x   X-coordinate to convert
    @param[in]  y   Y-coordinate to convert

    @return Returns the index coordinate i of (x,y)
  */
  inline uint32_t xy_to_i(int64_t x, int64_t y) const {
    assert(0<=x && x<view_width && 0<=y && y<view_height);
    return (uint32_t)y*(uint32_t)view_width+(uint32_t)x;
  }

  /**
    @brief Given a cell identified by an i-coordinate, return the i-coordinate
           of the neighbour identified by dx,dy

    @param[in]  i   i-coordinate of cell whose neighbour needs to be identified
    @param[in] dx   x-displacement of the neighbour from i
    @param[in] dy   y-displacement of the neighbour from i

    @return i-coordinate of the neighbour. Usually referred to as 'ni'
  */
  uint32_t n_to_i(uint32_t i, int64_t dx, int64_t dy) const {
    const auto [x, y] = i_to_xy(i);
    //Adding first could overflow
    if(dx<-x || dy<-y || dx>=view_width-x || dy>=view_height-y){
      return NO_I;
    }
    return xy_to_i(x+dx,y+dy);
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
  inline bool is_no_data(int64_t x, int64_t y) const {
    assert(0<=x && x<view_width);
    assert(0<=y && y<view_height);
    return is_no_data_value(_data[xy_to_i(x,y)]);
  }

  /**
    @brief Whether or not a cell is NoData using i coordinates

    @param[in]  i   i-coordinate of cell to test

    @return Returns TRUE if the cell is NoData
  */
  inline bool is_no_data(uint32_t i) const {
    assert(0<=i && i<size());
    return is_no_data_value(_data[i]);
  }

  /**
    @brief Whether or not a cell contains data using x,y coordinates

    @param[in]  x   X-coordinate of cell to test
    @param[in]  y   Y-coordinate of cell to test

    @return Returns TRUE if the cell contains data
  */
  inline bool is_data(int64_t x, int64_t y) const {
    assert(0<=x && x<view_width);
    assert(0<=y && y<view_height);
    return !is_no_data_value(_data[xy_to_i(x,y)]);
  }

  /**
    @brief Whether or not a cell contains data using i coordinates

    @param[in]  i   i-coordinate of cell to test

    @return Returns TRUE if the cell contains data
  */
  inline bool is_data(uint32_t i) const {
    assert(0<=i && i<size());
    return !is_no_data_value(_data[i]);
  }

  /**
    @brief Flips the raster from top to bottom
  */
  void flip_vert(){
    for(int64_t y=0;y<view_height/2;y++)
    for(int64_t x=0;x<view_width;x++)
      std::swap(_data[xy_to_i(x,y)], _data[xy_to_i(x,view_height-1-y)]);
  }

  /**
    @brief Flips the raster from side-to-side
  */
  void flip_horz(){
    for(int64_t y=0;y<view_height;y++){
      T *const row = _data.data()+xy_to_i(0,y);
      std::reverse(row, row+view_width);
    }
  }

  /**
    @brief Flips the raster about its diagonal axis, like a matrix tranpose.
  */
  void transpose(){
    const std::vector<T> old_data(_data.data(), _data.data()+size());
    for(int64_t y=0;y<view_height;y++)
    for(int64_t x=0;x<view_width;x++)
      _data[(uint32_t)x*(uint32_t)view_height+(uint32_t)y] = old_data[xy_to_i(x,y)];
    set_dimensions(view_height, view_width);
  }

  /**
    @brief Test whether a cell lies within the boundaries of the raster

    @param[in]  x   X-coordinate of cell to test
    @param[in]  y   Y-coordinate of cell to test

    @return TRUE if cell lies within the raster
  */
  inline bool in_grid(int64_t x, int64_t y) const {
    return 0<=x && x<view_width && 0<=y && y<view_height;
  }

  /*
    @brief Test whether a cell lies within the boundaries of the raster.

    Obviously this bears some difference from `in_grid(x,y)`.

    @param[in]  i   i-coordinate of cell to test

    @return TRUE if cell lies within the raster
  */
  // bool in_grid(uint32_t i) const {
  //   return 0<=i && i<size();
  // }

  /**
    @brief Test whether a cell lies on the boundary of the raster

    @param[in]  x   X-coordinate of cell to test
    @param[in]  y   X-coordinate of cell to test

    @return TRUE if cell lies on the raster's boundary
  */
  inline bool is_edge_cell(int64_t x, int64_t y) const {
    return x==0 || y==0 || x==view_width-1 || y==view_height-1;
  }

  ///@brief Determines whether an (x,y) pair is the top left of the DEM
  ///@return True, if the (x,y) pair is the top left of the DEM; otherwise, false
  bool is_top_left    (int64_t x, int64_t y) const { return x==0         && y==0;          }
  ///@brief Determines whether an (x,y) pair is the top right of the DEM
  ///@return True, if the (x,y) pair is the top right of the DEM; otherwise, false
  bool is_top_right   (int64_t x, int64_t y) const { return x==width()-1 && y==0;          }
  ///@brief Determines whether an (x,y) pair is the bottom left of the DEM
  ///@return True, if the (x,y) pair is the bottom left of the DEM; otherwise, false
  bool is_bottom_left (int64_t x, int64_t y) const { return x==0         && y==height()-1; }
  ///@brief Determines whether an (x,y) pair is the bottom right of the DEM
  ///@return True, if the (x,y) pair is the bottom right of the DEM; otherwise, false
  bool is_bottom_right(int64_t x, int64_t y) const { return x==width()-1 && y==height()-1; }

  ///@brief Determines whether an (x,y) pair is in the top row of the DEM
  ///@return True, if the (x,y) pair is in the top row of the DEM; otherwise, false
  bool is_top_row    (int64_t /*x*/, int64_t y) const { return y==0;          }
  ///@brief Determines whether an (x,y) pair is in the bottom row of the DEM
  ///@return True, if the (x,y) pair is in the bottom row of the DEM; otherwise, false
  bool is_bottom_row (int64_t /*x*/, int64_t y) const { return y==height()-1; }
  ///@brief Determines whether an (x,y) pair is in the left column of the DEM
  ///@return True, if the (x,y) pair is in the left column of the DEM; otherwise, false
  bool is_left_col   (int64_t x, int64_t /*y*/) const { return x==0;          }
  ///@brief Determines whether an (x,y) pair is in the right column of the DEM
  ///@return True, if the (x,y) pair is in the right column of the DEM; otherwise, false
  bool is_right_col  (int64_t x, int64_t /*y*/) const { return x==width()-1;  }

  /**
    @brief Test whether a cell lies on the boundary of the raster

    @param[in]  i   i-coordinate of cell to test

    @return TRUE if cell lies on the raster's boundary
  */
  bool is_edge_cell(uint32_t i) const {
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
    for(uint32_t i=0;i<size();i++)
      _data[i] = val;
  }

  /**
    @brief Resize the raster. Note: this clears all the raster's data.

    @param[in]   width0    New width of the raster
    @param[in]   height0   New height of the raster
    @param[in]   val0      Value to set all the cells to. Defaults to the
                          raster's template type default value
  */
  void resize(const int64_t width0, const int64_t height0, const T& val0 = T()){
    _data.resize(check_dimensions(width0, height0));
    set_dimensions(width0, height0);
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
  void expand(const int64_t new_width, const int64_t new_height, const T val){
    RDLOG_DEBUG<<"Array2D::expand(width,height,val)";

    const auto old_width  = width();
    const auto old_height = height();

    if(new_width==old_width && new_height==old_height){
      return;
    }
    //Check now since a failure after the data is moved would lose it
    check_dimensions(new_width, new_height);
    if(!owned()){
      throw std::runtime_error("RichDEM can only expand memory it owns!");
    }

    if(new_width<old_width){
      throw std::runtime_error("expand(): new_width<view_width");
    }
    if(new_height<old_height){
      throw std::runtime_error("expand(): new_height<view_height");
    }

    auto old_data = std::move(_data);   //This gets the pointer to the old data before it is replaced

    resize(new_width,new_height,val);

    for(int64_t y=0;y<old_height;y++)
    for(int64_t x=0;x<old_width;x++)
      _data[y*new_width+x] = old_data[y*old_width+x];
  }

  /**
    @brief Counts the number of cells which are not NoData.

    @return Returns the number of cells which are not NoData.
  */
  uint32_t num_data_cells() const {
    uint32_t count = 0;
    for(uint32_t i=0;i<size();i++)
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
  T& operator()(uint32_t i){
    assert(i<(uint32_t)view_width*view_height);
    return _data[i];
  }

  /**
    @brief Return cell value based on i-coordinate

    @param[in]   i    i-coordinate of cell whose data should be fetched.

    @return The value of the cell identified by 'i'
  */
  T operator()(uint32_t i) const {
    assert(i<(uint32_t)view_width*view_height);
    return _data[i];
  }

  /**
    @brief Return cell value based on x,y coordinates

    @param[in]   x    X-coordinate of cell whose data should be fetched.
    @param[in]   y    Y-coordinate of cell whose data should be fetched.

    @return The value of the cell identified by x,y
  */
  T& operator()(int64_t x, int64_t y){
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
  T operator()(int64_t x, int64_t y) const {
    assert(x>=0);
    assert(y>=0);
    assert(x<width());
    assert(y<height());
    return _data[xy_to_i(x,y)];
  }

  /**
    @brief Sets an entire row of a raster to a given value.

    @param[in]   y    The row to be set
    @param[in] val    The value to set the row to
  */
  void set_row(int64_t y, const T &val){
    for(int64_t x=0;x<view_width;x++)
      _data[xy_to_i(x,y)] = val;
  }

  /**
    @brief Sets an entire column of a raster to a given value.

    @param[in]   x    The column to be set
    @param[in] val    The value to set the column to
  */
  void set_col(int64_t x, const T &val){
    for(int64_t y=0;y<view_height;y++)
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

  ///Clears all raster data from RAM
  void clear(){
    _data = ManagedVector<T>();
  }

  /**
    @brief Multiplies the entire array by a scalar

    @param[in]     x     Value to multiply array by
  */
  void scale(const double x) {
    for(uint32_t i=0;i<size();i++)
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
