/**
  @file
  @brief RichDEM's algorithms as functions on flat arrays

  This is the recommended way of using RichDEM from C++ and the way other
  languages should bind to it. Grids are passed as GridViews: pointers to
  contiguous, row-major memory along with dimensions. RichDEM neither owns nor
  retains this memory, so anything which can provide a flat array (a
  `std::vector`, a NumPy array, a GDAL buffer) can be used directly.

  \code
  std::vector<float> dem = ...;  //width*height elevations
  std::vector<float> filled(dem.size());
  richdem::fill_depressions<float>(
    {dem.data(), width, height}, {filled.data(), width, height}, -9999
  );
  \endcode

  The functions share the following conventions:

  - Functions are compiled for `float`, `double`, and all of the standard
    signed and unsigned integers from 8 to 64 bits.
  - Inputs aren't modified. The output may be the same memory as the input if
    they have the same type; otherwise, they mustn't overlap.
  - NoData is optional. When given, it may be any value, including NaN, and
    its magnitude has no effect on the result. Cells with this value are not
    part of the terrain. Water can drain into them.
  - NoData cells keep their value in outputs of the same type as the input and
    are NaN in floating-point outputs of other types, unless otherwise noted.
  - Cells which contain data must be finite.
  - Invalid arguments raise `std::invalid_argument`. This covers whatever can be
    checked at little cost. Checks which take a while are left to functions whose
    names begin with `check_`, so that those who know their data don't pay for them.
*/
#pragma once

#include <richdem/common/constants.hpp>
#include <richdem/depressions/depression_hierarchy.hpp>

#include <cstdint>
#include <optional>
#include <string>
#include <type_traits>

namespace richdem {

///A grid whose memory belongs to somebody else. Cells are contiguous and
///row-major: cell (x,y) is at `data[y*width+x]`.
template<class T>
struct GridView {
  T      *data   = nullptr; ///< The first cell
  int64_t width  = 0;       ///< Number of cells in each row
  int64_t height = 0;       ///< Number of rows

  GridView() = default;

  ///View existing memory, which must contain `width*height` cells
  GridView(T *data, int64_t width, int64_t height) : data(data), width(width), height(height) {}

  ///A view of mutable cells is also a view of constant cells
  template<class U, class = std::enable_if_t<std::is_same_v<const U, T>>>
  GridView(const GridView<U> &o) : data(o.data), width(o.width), height(o.height) {}

  ///Number of cells
  int64_t size() const { return width*height; }
};

namespace detail {
  template<class T> struct identity { using type = T; };
}

///Marks cells without data. Use `std::nullopt` if every cell contains data.
template<class T>
using NoData = std::optional<typename detail::identity<T>::type>;

/**
  @brief Raise the cells of each depression to the level of its outlet

  @param[in]  dem      Elevations
  @param[out] out      Elevations without depressions
  @param[in]  no_data  Value of cells which aren't part of the terrain
  @param[in]  topology Whether water can move diagonally
*/
template<class T>
void fill_depressions(
  GridView<const T> dem,
  GridView<T> out,
  NoData<T> no_data = std::nullopt,
  Topology topology = Topology::D8
);

/**
  @brief Fill depressions such that every cell drains

  Each filled cell is raised to the next representable number above the cell it
  drains to. If the type lacks the precision for this, cells may be raised above
  their surroundings, so prefer `double`. If there is no such number, raises
  `std::invalid_argument`.

  Only available for `float` and `double`.

  @param[in]  dem      Elevations
  @param[out] out      Elevations without depressions or flats
  @param[in]  no_data  Value of cells which aren't part of the terrain
  @param[in]  topology Whether water can move diagonally
*/
template<class T>
void fill_depressions_epsilon(
  GridView<const T> dem,
  GridView<T> out,
  NoData<T> no_data = std::nullopt,
  Topology topology = Topology::D8
);

/**
  @brief Fill depressions, but only if they're small

  A depression is a connected set of cells which are lower than the level at which
  water escapes from them. Those which share an outlet are measured separately.

  @param[in]  dem      Elevations
  @param[out] out      Elevations without small depressions
  @param[in]  max_size Greatest number of cells in a depression which is filled
  @param[in]  no_data  Value of cells which aren't part of the terrain
  @param[in]  topology Whether water can move diagonally
*/
template<class T>
void fill_small_depressions(
  GridView<const T> dem,
  GridView<T> out,
  uint64_t max_size,
  NoData<T> no_data = std::nullopt,
  Topology topology = Topology::D8
);

/**
  @brief Carve a channel from the bottom of each depression to a lower cell

  Unless there's a gradient, cells which are lower than all of their neighbours are
  first raised to the lowest neighbour. Flat areas may remain in the output.

  @param[in]  dem        Elevations
  @param[out] out        Elevations without depressions
  @param[in]  no_data    Value of cells which aren't part of the terrain
  @param[in]  topology   Whether water can move diagonally
  @param[in]  gradient   How far channels fall with each cell, regardless of whether they
                         move diagonally. If this isn't zero, it's rounded up to a number
                         with few digits, which is at most 1.5 times as large, and
                         elevations must be floating-point. Only channels slope: other
                         flat areas stay flat. This counts towards limits on depth.
*/
template<class T>
void breach_depressions(
  GridView<const T> dem,
  GridView<T> out,
  NoData<T> no_data = std::nullopt,
  Topology topology = Topology::D8,
  double gradient = 0
);

/**
  @brief Breach only those depressions which don't need a long or deep channel

  Unless there's a gradient, cells which are lower than all of their neighbours are
  first raised to the lowest neighbour. Other depressions remain. To eliminate them,
  use fill_depressions() on the result.

  @param[in]  dem        Elevations
  @param[out] out        Elevations with fewer depressions
  @param[in]  max_length Greatest number of cells in a channel, including the one
                         at the bottom of the depression
  @param[in]  max_depth  Greatest amount by which a cell can be lowered
  @param[in]  no_data    Value of cells which aren't part of the terrain
  @param[in]  topology   Whether water can move diagonally
  @param[in]  gradient   How far channels fall with each cell, regardless of whether they
                         move diagonally. If this isn't zero, it's rounded up to a number
                         with few digits, which is at most 1.5 times as large, and
                         elevations must be floating-point. Only channels slope: other
                         flat areas stay flat. This counts towards limits on depth.
*/
template<class T>
void breach_depressions_selective(
  GridView<const T> dem,
  GridView<T> out,
  uint32_t max_length,
  double max_depth,
  NoData<T> no_data = std::nullopt,
  Topology topology = Topology::D8,
  double gradient = 0
);

/**
  @brief Breach depressions as far as limits on the length and depth of channels permit

  Each depression is drained to the lowest level for which its channel respects the
  limits. This leaves shallower depressions. To eliminate them, use fill_depressions()
  on the result. As above, single-cell pits are raised first unless there's a
  gradient.

  @param[in]  dem        Elevations
  @param[out] out        Elevations with fewer and shallower depressions
  @param[in]  max_length Greatest number of cells which a channel can lower
  @param[in]  max_depth  Greatest amount by which a cell can be lowered
  @param[in]  no_data    Value of cells which aren't part of the terrain
  @param[in]  topology   Whether water can move diagonally
  @param[in]  gradient   How far channels fall with each cell, regardless of whether they
                         move diagonally. If this isn't zero, it's rounded up to a number
                         with few digits, which is at most 1.5 times as large, and
                         elevations must be floating-point. Only channels slope: other
                         flat areas stay flat. This counts towards limits on depth.
*/
template<class T>
void breach_depressions_constrained(
  GridView<const T> dem,
  GridView<T> out,
  uint32_t max_length,
  double max_depth,
  NoData<T> no_data = std::nullopt,
  Topology topology = Topology::D8,
  double gradient = 0
);

///Whether a DEM has any cells which water can't leave without moving uphill
template<class T>
bool has_depressions(
  GridView<const T> dem,
  NoData<T> no_data = std::nullopt,
  Topology topology = Topology::D8
);

/**
  @brief Raise the cells of flat areas slightly so that they drain

  Flats without outlets are unaffected, so depressions should be removed first.
  Uses a D8 topology.

  Only available for `float` and `double`.

  @param[in]  dem      Elevations
  @param[out] out      Elevations without drainable flats
  @param[in]  no_data  Value of cells which aren't part of the terrain
*/
template<class T>
void resolve_flats(
  GridView<const T> dem,
  GridView<T> out,
  NoData<T> no_data = std::nullopt
);

/**
  @brief Determine how D8 apportions each cell's flow among its neighbours

  All flow goes to the steepest of 8 neighbours. O'Callaghan and Mark (1984).

  All of the `flow_proportions` functions share these conventions. Cells on the
  edge of the grid don't direct flow anywhere. Water drains into NoData, so a cell
  with a NoData neighbour sends all of its flow to one such neighbour, where it
  leaves the terrain. Cells are assumed to be square.

  @param[in]  dem      Elevations
  @param[out] props    Array of `height*width*9` values. The first value of each
                       cell is `HAS_FLOW_GEN`, `NO_FLOW_GEN`, or `NO_DATA_GEN`.
                       The remaining values are the proportions of the cell's
                       flow which go to neighbours 1-8 (see constants.hpp).
                       Values which aren't positive indicate no flow.
  @param[in]  no_data  Value of cells which aren't part of the terrain
*/
template<class T>
void flow_proportions_d8(GridView<const T> dem, float *props, NoData<T> no_data = std::nullopt);

///All flow goes to the steepest of 4 neighbours. O'Callaghan and Mark (1984).
template<class T>
void flow_proportions_d4(GridView<const T> dem, float *props, NoData<T> no_data = std::nullopt);

///Randomized D8. Fairfield and Leymarie (1991).
///The same `seed` always gives the same result.
template<class T>
void flow_proportions_rho8(GridView<const T> dem, float *props, NoData<T> no_data = std::nullopt, uint64_t seed = 0);

///Randomized D4. Fairfield and Leymarie (1991).
///The same `seed` always gives the same result.
template<class T>
void flow_proportions_rho4(GridView<const T> dem, float *props, NoData<T> no_data = std::nullopt, uint64_t seed = 0);

///Flow goes to one or two neighbours by angle. Tarboton (1997).
template<class T>
void flow_proportions_dinf(GridView<const T> dem, float *props, NoData<T> no_data = std::nullopt);

///Flow goes to all lower neighbours by slope and contour length. Quinn et al. (1991).
template<class T>
void flow_proportions_quinn(GridView<const T> dem, float *props, NoData<T> no_data = std::nullopt);

///Flow goes to all lower neighbours by slope raised to an exponent. Holmgren (1994).
///Recommends an `exponent` of 4-6.
template<class T>
void flow_proportions_holmgren(GridView<const T> dem, float *props, double exponent, NoData<T> no_data = std::nullopt);

///Flow goes to all lower neighbours by slope raised to an exponent. Freeman (1991).
///Recommends an `exponent` of about 1.1.
template<class T>
void flow_proportions_freeman(GridView<const T> dem, float *props, double exponent, NoData<T> no_data = std::nullopt);

/**
  @brief Accumulate flow using flow proportions, such as those of flow_proportions_d8()

  Raises `std::invalid_argument` if flow goes in a loop or leaves the grid. If the
  proportions didn't come from RichDEM, consider using check_flow_proportions() first.

  @param[in]  props    Array of `height*width*9` proportions. NaN indicates no flow.
  @param[out] accum    Flow passing through each cell, including the flow it
                       generates itself. `ACCUM_NO_DATA` (-1) where there is no data.
  @param[in]  weights  Flow generated by each cell. If the view is empty, each
                       cell generates one unit.
                       It's an error for a cell to have a negative or NaN weight,
                       unless the cell is NoData.
*/
void flow_accumulation(
  const float *props,
  GridView<double> accum,
  GridView<const double> weights = {}
);

/**
  @brief Check flow proportions which didn't come from RichDEM

  Raises `std::invalid_argument` if any are infinite or NaN, or if those of any cell
  add up to more than 1. This examines all of the proportions, so flow_accumulation()
  doesn't do it for you.

  @param[in]  props  Array of `height*width*9` proportions
  @param[in]  width  Width of the grid
  @param[in]  height Height of the grid
*/
void check_flow_proportions(const float *props, int64_t width, int64_t height);

/**
  @brief Determine the direction in which each cell drains, including those of flats

  Each cell drains to the steepest of its 8 neighbours. Cells in flats drain
  towards the flat's outlet. Fill or breach depressions first.

  Unlike flow proportions, cells on the edge of the grid can direct flow off of it.

  @param[in]  dem      Elevations
  @param[out] flowdirs Directions. 1-8 indicate flow to the corresponding neighbour
                       (see constants.hpp), 0 indicates no flow, and
                       `FLOWDIR_NO_DATA` (255) indicates NoData.
  @param[in]  no_data  Value of cells which aren't part of the terrain
*/
template<class T>
void flow_directions_d8(GridView<const T> dem, GridView<uint8_t> flowdirs, NoData<T> no_data = std::nullopt);

/**
  @brief Determine the direction in which each cell drains without altering the terrain

  Water leaves depressions along the lowest path out of them, so there's no need to fill
  or breach them. This works for every type of elevation. Metz et al. (2011).

  Every cell drains and no directions form a loop. Cells drain to the neighbour which is
  on the lowest path. This is usually, but not always, the steepest neighbour.

  @param[in]  dem      Elevations
  @param[out] flowdirs Directions. 1-8 indicate flow to the corresponding neighbour
                       (see constants.hpp). Cells on the edge of the grid direct flow
                       off of it. `FLOWDIR_NO_DATA` (255) indicates NoData.
  @param[in]  no_data  Value of cells which aren't part of the terrain
*/
template<class T>
void flow_directions_least_cost(GridView<const T> dem, GridView<uint8_t> flowdirs, NoData<T> no_data = std::nullopt);

/**
  @brief Label the cells which drain to the same place

  Each cell from which water leaves the terrain, on the edge of the grid or next to
  NoData, has its own watershed. Water moves as in flow_directions_least_cost(), so
  there's no need to fill or breach depressions. Barnes et al. (2014).

  @param[in]  dem      Elevations
  @param[out] labels   Labels, which count up from 1. `WATERSHED_NO_DATA` (-1) where
                       there is no data.
  @param[in]  no_data  Value of cells which aren't part of the terrain

  @return The number of watersheds
*/
template<class T>
int32_t watersheds(GridView<const T> dem, GridView<int32_t> labels, NoData<T> no_data = std::nullopt);

/**
  @brief Accumulate flow using D8 flow directions

  @param[in]  flowdirs Directions. 0 indicates no flow and 1-8 indicate flow to
                       the corresponding neighbour (see constants.hpp).
  @param[out] accum    Flow passing through each cell, including the flow it
                       generates itself. `ACCUM_NO_DATA` (-1) where there is no data.
  @param[in]  no_data  Value of cells which aren't part of the terrain
  @param[in]  weights  Flow generated by each cell. If the view is empty, each
                       cell generates one unit.
                       It's an error for a cell to have a negative or NaN weight,
                       unless the cell is NoData.
*/
template<class T>
void flow_accumulation_from_d8(
  GridView<const T> flowdirs,
  GridView<double> accum,
  NoData<T> no_data              = std::nullopt,
  GridView<const double> weights = {}
);

/**
  @brief Calculate the slope of each cell as rise over run. Horn (1981)

  For percentages, multiply by 100. For radians, take the arctangent.

  @param[in]  dem      Elevations
  @param[out] out      Slopes
  @param[in]  cell     Dimensions of a cell in the same units as the elevations. If
                       the units differ, multiply the slopes by the number of
                       horizontal units in a vertical unit.
  @param[in]  no_data  Value of cells which aren't part of the terrain
*/
template<class T>
void slope(GridView<const T> dem, GridView<float> out, CellSize cell = {}, NoData<T> no_data = std::nullopt);

/**
  @brief Calculate the direction each cell faces. Horn (1981)

  @param[in]  dem      Elevations
  @param[out] out      Degrees clockwise from the top of the grid; -1 if flat
  @param[in]  cell     Dimensions of a cell. Only their ratio matters.
  @param[in]  no_data  Value of cells which aren't part of the terrain
*/
template<class T>
void aspect(GridView<const T> dem, GridView<float> out, CellSize cell = {}, NoData<T> no_data = std::nullopt);

/**
  @brief Calculate the curvature of each cell. Zevenbergen and Thorne (1987)

  @param[in]  dem      Elevations
  @param[out] out      Curvatures, multiplied by 100
  @param[in]  cell     Length of a cell's side. Cells must be square.
  @param[in]  no_data  Value of cells which aren't part of the terrain
*/
template<class T>
void curvature(GridView<const T> dem, GridView<float> out, double cell = 1, NoData<T> no_data = std::nullopt);

///Curvature perpendicular to the slope, which affects whether flow converges.
///See curvature() for the arguments.
template<class T>
void planform_curvature(GridView<const T> dem, GridView<float> out, double cell = 1, NoData<T> no_data = std::nullopt);

///Curvature parallel to the slope, which affects whether flow accelerates.
///See curvature() for the arguments.
template<class T>
void profile_curvature(GridView<const T> dem, GridView<float> out, double cell = 1, NoData<T> no_data = std::nullopt);

///Curvature in whichever direction it is least. Wood (1996)
///
///Unlike profile and planform curvature, this and maximum_curvature() don't depend on the
///direction of the slope, so they're also meaningful where the terrain is flat. The two
///add up to curvature(). Valleys have negative minimum curvatures and ridges have positive
///maximum curvatures. See curvature() for the arguments.
///
///If the two differ in magnitude by a factor of more than about 1e15, the smaller may be
///lost to rounding.
template<class T>
void minimum_curvature(GridView<const T> dem, GridView<float> out, double cell = 1, NoData<T> no_data = std::nullopt);

///Curvature in whichever direction it is greatest. See minimum_curvature().
template<class T>
void maximum_curvature(GridView<const T> dem, GridView<float> out, double cell = 1, NoData<T> no_data = std::nullopt);

/**
  @brief Calculate where water tends to gather. Beven and Kirkby (1979)

  This is `ln(a/slope)`, where `a` is the specific catchment area: the area upstream of a
  cell divided by the cell's width. If cells aren't square, their width is taken to be
  that of a square of the same area.

  @param[in]  accum     Number of cells upstream, from flow_accumulation().
                        `ACCUM_NO_DATA` (-1) where there is no data.
  @param[in]  slope     Rise over run, from slope(). NaN where there is no data. Prefer
                        slopes of the original terrain, not those of filled depressions.
  @param[out] out       The index, or NaN where there is no data
  @param[in]  cell      Dimensions of a cell
  @param[in]  min_slope Lesser slopes are raised to this, since the index of flat cells
                        would otherwise be infinite
*/
void topographic_wetness_index(
  GridView<const double> accum,
  GridView<const float> slope,
  GridView<float> out,
  CellSize cell    = {},
  double min_slope = 0.001
);

/**
  @brief Calculate the erosive power of flowing water. Moore et al. (1991)

  This is `a*slope`, where `a` is the specific catchment area. Some authors use its
  logarithm. See topographic_wetness_index() for the arguments.
*/
void stream_power_index(
  GridView<const double> accum,
  GridView<const float> slope,
  GridView<float> out,
  CellSize cell = {}
);

/**
  @brief Find the cells from which any flow reaches a set of targets

  With a metric which divides flow between neighbours, the upslope cells of different
  targets can overlap. Water stops at the bottom of depressions, so fill or breach them
  first, or use upslope_cells_from_d8().

  @param[in]  props    Array of `height*width*9` proportions, such as those of
                       flow_proportions_quinn(). Cells on the edge of the grid don't
                       direct flow anywhere, so they're only included if they're targets.
  @param[in]  targets  Cells which aren't zero are targets. They can be NoData, such as
                       those of a lake.
  @param[out] upslope  1 for the targets and the cells upslope of them. Otherwise, 0.
*/
void upslope_cells(const float *props, GridView<const uint8_t> targets, GridView<uint8_t> upslope);

/**
  @brief Find the cells from which flow reaches a set of targets using D8 flow directions

  Use flow_directions_least_cost() to include cells whose water has to leave a
  depression first.

  @param[in]  flowdirs Directions from 0 (no flow) to 8
  @param[in]  targets  Cells which aren't zero are targets. They can be NoData.
  @param[out] upslope  1 for the targets and the cells upslope of them. Otherwise, 0.
  @param[in]  no_data  Value of NoData cells in `flowdirs`
*/
template<class T>
void upslope_cells_from_d8(
  GridView<const T> flowdirs,
  GridView<const uint8_t> targets,
  GridView<uint8_t> upslope,
  NoData<T> no_data = std::nullopt
);

/**
  @brief Calculate the surface area of the terrain. Jenness (2004)

  @param[in]  dem      Elevations
  @param[in]  cell     Dimensions of a cell
  @param[in]  z_scale  Number of horizontal units in a vertical unit
  @param[in]  no_data  Value of cells which aren't part of the terrain

  @return Area in square horizontal units
*/
template<class T>
double surface_area(GridView<const T> dem, CellSize cell = {}, double z_scale = 1, NoData<T> no_data = std::nullopt);

/**
  @brief Calculate the length of the terrain's border with NoData and the edge of the grid

  @param[in]  dem      Elevations
  @param[in]  cell     Dimensions of a cell
  @param[in]  no_data  Value of cells which aren't part of the terrain
*/
template<class T>
double perimeter(GridView<const T> dem, CellSize cell = {}, NoData<T> no_data = std::nullopt);

/**
  @brief Find low-lying cells which are connected to the edge of the grid

  Useful for generating the ocean needed by depression_hierarchy(). Low-lying
  cells in the interior, such as those below sea level, aren't ocean unless a
  path of other such cells connects them to the edge.

  @param[in]  dem      Elevations
  @param[out] ocean    1 for ocean cells and 0 for all others
  @param[in]  level    Elevation at and below which a cell can be ocean
  @param[in]  no_data  Value of cells which aren't part of the terrain. These
                       are always ocean.
*/
void ocean_from_edge(
  GridView<const double> dem,
  GridView<uint8_t> ocean,
  double level,
  NoData<double> no_data = std::nullopt
);

/**
  @brief Determine how depressions nest within and spill into one another

  Uses a D8 topology. Water can't leave the grid except by way of ocean cells.

  @param[in]  dem      Elevations
  @param[in]  ocean    Non-zero for cells to which water ultimately drains. At
                       least one cell must be ocean. NoData cells are ocean too.
  @param[out] labels   Leaf depression each cell belongs to, or `dephier::OCEAN`
  @param[out] flowdirs Direction (0-8) in which each cell drains
  @param[in]  no_data  Value of cells which aren't part of the terrain
*/
dephier::DepressionHierarchy<double> depression_hierarchy(
  GridView<const double> dem,
  GridView<const uint8_t> ocean,
  GridView<dephier::dh_label_t> labels,
  GridView<flowdir_t> flowdirs,
  NoData<double> no_data = std::nullopt
);

/**
  @brief Move water downhill until it reaches the ocean or fills depressions

  @param[in]     dem       Elevations
  @param[in]     labels    From depression_hierarchy()
  @param[in]     flowdirs  From depression_hierarchy()
  @param[in,out] hierarchy From depression_hierarchy(). Its water volumes are
                           updated; it can be reused.
  @param[in,out] wtd       Water table depth: positive for standing water and
                           negative for unsaturated soil. Set to 0 in the ocean.
*/
void fill_spill_merge(
  GridView<const double> dem,
  GridView<const dephier::dh_label_t> labels,
  GridView<const flowdir_t> flowdirs,
  dephier::DepressionHierarchy<double> &hierarchy,
  GridView<double> wtd
);

}
