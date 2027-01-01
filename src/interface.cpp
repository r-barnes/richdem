#include <richdem/interface.hpp>

#include <richdem/common/array2d.hpp>
#include <richdem/depressions/barnes2014.hpp>
#include <richdem/depressions/depressions.hpp>
#include <richdem/depressions/fill_spill_merge.hpp>
#include <richdem/depressions/lindsay2016.hpp>
#include <richdem/flats/flats.hpp>
#include <richdem/flowmet/fairfield1991.hpp>
#include <richdem/flowmet/freeman1991.hpp>
#include <richdem/flowmet/holmgren1994.hpp>
#include <richdem/flowmet/ocallaghan1984.hpp>
#include <richdem/flowmet/quinn1991.hpp>
#include <richdem/flowmet/tarboton1997.hpp>
#include <richdem/methods/flow_accumulation_generic.hpp>
#include <richdem/methods/terrain_attributes.hpp>
#include <richdem/misc/misc_methods.hpp>

#include <array>
#include <cmath>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <vector>

namespace richdem {

namespace {

///Many of the algorithms require that NoData be less than every elevation. To
///ensure this, and to limit the number of types for which the algorithms must
///be compiled, the algorithms operate on one of these types. Each has room for
///every value of the types it stands in for along with the NoData sentinel.
///(The exception is 64-bit integers, which are checked at run-time.)
template<class T>
using Work = std::conditional_t<std::is_floating_point_v<T>, T,
             std::conditional_t<(sizeof(T)<=2), int32_t, int64_t>>;

template<class W>
constexpr W work_no_data(){
  if constexpr(std::is_floating_point_v<W>){
    return -std::numeric_limits<W>::infinity();
  } else {
    return std::numeric_limits<W>::lowest();
  }
}

template<class T>
bool equals_no_data(const T val, const std::optional<T> &no_data){
  if(!no_data){
    return false;
  }
  if constexpr(std::is_floating_point_v<T>){
    return val==*no_data || (std::isnan(val) && std::isnan(*no_data));
  } else {
    return val==*no_data;
  }
}

template<class T>
void check_grid(const GridView<T> &grid, const std::string &name){
  if(grid.data==nullptr){
    throw std::invalid_argument(name+" has no data!");
  }
  if(grid.width<1 || grid.height<1){
    throw std::invalid_argument(name+" must have at least one cell!");
  }
  //The algorithms use 32-bit signed integers for the addresses of cells
  constexpr int64_t max_cells = std::numeric_limits<int32_t>::max();
  if(grid.width>max_cells/grid.height){
    throw std::invalid_argument(name+" has too many cells! At most "+std::to_string(max_cells)+" are supported.");
  }
}

template<class T, class U>
void check_same_size(const GridView<T> &a, const std::string &a_name, const GridView<U> &b, const std::string &b_name){
  check_grid(b, b_name);
  if(a.width!=b.width || a.height!=b.height){
    throw std::invalid_argument(a_name+" and "+b_name+" must have the same dimensions!");
  }
}

template<class T>
Array2D<T> wrap(const GridView<T> &grid){
  return Array2D<T>(grid.data, grid.width, grid.height);
}

///Raise an error if a grid has values which the algorithms can't handle
template<class T>
void check_values(const GridView<const T> &grid, const std::optional<T> &no_data, const std::string &name){
  using W = Work<T>;
  check_grid(grid, name);

  bool bad = false;
  #pragma omp parallel for reduction(||:bad)
  for(int64_t i=0;i<grid.size();i++){
    const T val = grid.data[i];
    if constexpr(std::is_floating_point_v<T>){
      bad = bad || (!std::isfinite(val) && !equals_no_data(val, no_data));
    } else if constexpr(std::is_same_v<T, uint64_t>){
      bad = bad || (val>static_cast<uint64_t>(std::numeric_limits<W>::max()) && !equals_no_data(val, no_data));
    } else if constexpr(std::is_same_v<T, W>){
      bad = bad || (val==work_no_data<W>() && !equals_no_data(val, no_data));
    }
  }

  if(bad){
    throw std::invalid_argument(name+(std::is_floating_point_v<T>
      ? " contains infinite or NaN values which aren't marked as NoData!"
      : " contains integers which are too large in magnitude!"
    ));
  }
}

///Whether writing to one grid would alter the other
template<class T, class U>
bool overlaps(const GridView<const T> &a, const GridView<U> &b){
  const auto a0 = reinterpret_cast<std::uintptr_t>(a.data);
  const auto b0 = reinterpret_cast<std::uintptr_t>(b.data);
  return a0<b0+b.size()*sizeof(U) && b0<a0+a.size()*sizeof(T);
}

///Copy a grid into the form needed by the algorithms. If the algorithm's result will be
///written to `out` then the copy uses its memory, if possible.
template<class T>
Array2D<Work<T>> to_work(
  const GridView<const T> &grid, const std::optional<T> &no_data, const std::string &name, const GridView<T> &out = {}
){
  using W = Work<T>;
  check_values(grid, no_data, name);

  Array2D<W> ret;
  if constexpr(std::is_same_v<T, W>){
    //If the output is also the input, leave it alone in case the algorithm fails
    if(out.data!=nullptr && !overlaps(grid, out)){
      ret = wrap(out);
    }
  }
  if(ret.empty()){
    ret.resize(grid.width, grid.height);
  }
  ret.set_no_data(work_no_data<W>());

  #pragma omp parallel for
  for(int64_t i=0;i<grid.size();i++)
    ret(i) = equals_no_data(grid.data[i], no_data) ? work_no_data<W>() : static_cast<W>(grid.data[i]);

  return ret;
}

///View a grid without copying it. This is for algorithms which don't alter the grid and
///don't mind what the NoData value is.
template<class T>
const Array2D<T> view_only(const GridView<const T> &grid, const std::optional<T> &no_data, const std::string &name){
  check_values(grid, no_data, name);
  auto ret = wrap(GridView<T>(const_cast<T*>(grid.data), grid.width, grid.height));
  if(no_data){
    ret.set_no_data(*no_data);
  } else {
    ret.clear_no_data();
  }
  return ret;
}

///Copy the result of an algorithm to the output, leaving NoData cells alone
template<class T>
void from_work(const Array2D<Work<T>> &work, const GridView<T> &out, const std::optional<T> &no_data){
  if(no_data){
    //Algorithms can make new elevations. Check these first since the output might be the input.
    bool collides = false;
    #pragma omp parallel for reduction(||:collides)
    for(int64_t i=0;i<out.size();i++)
      collides = collides || (!work.is_no_data(i) && equals_no_data(static_cast<T>(work(i)), no_data));
    if(collides){
      throw std::invalid_argument("The result has an elevation which is the same as NoData! Use a different NoData value.");
    }
  }

  #pragma omp parallel for
  for(int64_t i=0;i<out.size();i++)
    out.data[i] = work.is_no_data(i) ? *no_data : static_cast<T>(work(i));
}

void fill_weights(const GridView<double> &accum, const GridView<const double> &weights){
  check_grid(accum, "The accumulation");
  if(weights.data!=nullptr){
    check_same_size(weights, "The weights", accum, "the accumulation");
  }

  #pragma omp parallel for
  for(int64_t i=0;i<accum.size();i++)
    accum.data[i] = (weights.data==nullptr) ? 1 : weights.data[i];
}

///Calculates flow proportions using `metric(elevations, props)`
template<class T, class F>
void apportion(const GridView<const T> &dem, float *const props, const std::optional<T> &no_data, const F metric){
  if(props==nullptr){
    throw std::invalid_argument("The proportions have no data!");
  }
  const auto work = to_work<T>(dem, no_data, "The DEM");
  metric(work, props);
}

void check_exponent(const double exponent){
  if(!(exponent>0) || !std::isfinite(exponent)){
    throw std::invalid_argument("The exponent must be positive!");
  }
}

void check_cell_size(const CellSize cell){
  if(!(cell.x>0) || !(cell.y>0) || !std::isfinite(cell.x) || !std::isfinite(cell.y)){
    throw std::invalid_argument("Cell dimensions must be positive!");
  }
}

///Calculates a terrain attribute using `calculate(elevations, result, cell)`
template<class T, class F>
void attribute(
  const GridView<const T> &dem, const GridView<float> &out, const CellSize cell, const std::optional<T> &no_data, const F calculate
){
  check_cell_size(cell);
  check_grid(dem, "The DEM");
  check_same_size(dem, "The DEM", out, "the output");
  auto result = wrap(out);
  if(overlaps(dem, out)){
    calculate(to_work<T>(dem, no_data, "The DEM"), result, cell); //Neighbours are read after cells are written
  } else {
    calculate(view_only<T>(dem, no_data, "The DEM"), result, cell);
  }
}

///Calculates an index using `calculate(specific catchment area, slope)`
template<class F>
void topographic_index(
  const GridView<const double> &accum, const GridView<const float> &slope, const GridView<float> &out, const CellSize cell, const F calculate
){
  check_cell_size(cell);
  check_grid(accum, "The accumulation");
  check_same_size(accum, "The accumulation", slope, "the slopes");
  check_same_size(accum, "The accumulation", out, "the output");

  //The upstream area divided by the width of a cell
  const double width = std::sqrt(cell.area());

  bool negative = false;
  #pragma omp parallel for reduction(||:negative)
  for(int64_t i=0;i<accum.size();i++){
    if(accum.data[i]==ACCUM_NO_DATA || std::isnan(slope.data[i])){
      out.data[i] = std::numeric_limits<float>::quiet_NaN();
      continue;
    }
    negative    = negative || !(accum.data[i]>=0) || slope.data[i]<0; //True if the accumulation is NaN
    out.data[i] = calculate(accum.data[i]*width, slope.data[i]);
  }
  if(negative){
    throw std::invalid_argument("The accumulation and slopes must not be negative, except where there is no data!");
  }
}

///Raises an error if a value isn't a D8 flow direction
template<class T>
void check_direction(const T val){
  if(!(val>=T(0) && val<=T(8)) || static_cast<T>(static_cast<int>(val))!=val){
    throw std::invalid_argument("Flow directions must be in the range 0-8!");
  }
}

///Moves upslope from the targets. `flows(i,n)` is whether cell `i` directs flow to its
///nth neighbour.
template<class F>
void find_upslope_cells(const GridView<const uint8_t> &targets, const GridView<uint8_t> &upslope, const F flows){
  const auto width  = upslope.width;
  const auto height = upslope.height;

  std::vector<int64_t> unexplored;
  for(int64_t i=0;i<upslope.size();i++){
    upslope.data[i] = targets.data[i]!=0;
    if(upslope.data[i]){
      unexplored.push_back(i);
    }
  }

  while(!unexplored.empty()){
    const auto i = unexplored.back();
    unexplored.pop_back();
    for(int n=1;n<=8;n++){
      const int64_t nx = i%width+d8x[n];
      const int64_t ny = i/width+d8y[n];
      if(nx<0 || ny<0 || nx>=width || ny>=height){
        continue;
      }
      const auto ni = ny*width+nx;
      if(!upslope.data[ni] && flows(ni, d8_inverse[n])){
        upslope.data[ni] = 1;
        unexplored.push_back(ni);
      }
    }
  }
}

[[noreturn]] void bad_enum(const std::string &name){
  throw std::invalid_argument("Unrecognised "+name+"!");
}

}



template<class T>
void fill_depressions(GridView<const T> dem, GridView<T> out, NoData<T> no_data, Topology topology){
  check_grid(dem, "The DEM");
  check_same_size(dem, "The DEM", out, "the output");
  auto work = to_work<T>(dem, no_data, "The DEM", out);

  switch(topology){
    case Topology::D8: fill_depressions_in_place<Topology::D8>(work); break;
    case Topology::D4: fill_depressions_in_place<Topology::D4>(work); break;
    default: bad_enum("topology");
  }

  from_work<T>(work, out, no_data);
}



template<class T>
void fill_depressions_epsilon(GridView<const T> dem, GridView<T> out, NoData<T> no_data, Topology topology){
  check_grid(dem, "The DEM");
  check_same_size(dem, "The DEM", out, "the output");
  auto work = to_work<T>(dem, no_data, "The DEM", out);

  switch(topology){
    case Topology::D8: fill_depressions_epsilon_in_place<Topology::D8>(work); break;
    case Topology::D4: fill_depressions_epsilon_in_place<Topology::D4>(work); break;
    default: bad_enum("topology");
  }

  from_work<T>(work, out, no_data);
}



template<class T>
void fill_small_depressions(GridView<const T> dem, GridView<T> out, uint64_t max_size, NoData<T> no_data, Topology topology){
  check_grid(dem, "The DEM");
  check_same_size(dem, "The DEM", out, "the output");
  auto work = to_work<T>(dem, no_data, "The DEM", out);

  switch(topology){
    case Topology::D8: priority_flood_barnes2014_max_dep<Topology::D8>(work, max_size); break;
    case Topology::D4: priority_flood_barnes2014_max_dep<Topology::D4>(work, max_size); break;
    default: bad_enum("topology");
  }

  from_work<T>(work, out, no_data);
}



template<class T>
void breach_depressions(GridView<const T> dem, GridView<T> out, NoData<T> no_data, Topology topology, double gradient){
  check_grid(dem, "The DEM");
  check_same_size(dem, "The DEM", out, "the output");
  auto work = to_work<T>(dem, no_data, "The DEM", out);

  switch(topology){
    case Topology::D8: breach_depressions_in_place<Topology::D8>(work, gradient); break;
    case Topology::D4: breach_depressions_in_place<Topology::D4>(work, gradient); break;
    default: bad_enum("topology");
  }

  from_work<T>(work, out, no_data);
}



template<class T>
void breach_depressions_selective(
  GridView<const T> dem, GridView<T> out, uint32_t max_length, double max_depth, NoData<T> no_data, Topology topology,
  double gradient
){
  if(!(max_depth>=0)){
    throw std::invalid_argument("The maximum depth must not be negative!");
  }
  check_grid(dem, "The DEM");
  check_same_size(dem, "The DEM", out, "the output");
  auto work = to_work<T>(dem, no_data, "The DEM", out);

  switch(topology){
    case Topology::D8: selective_breaching_lindsay2016<Topology::D8>(work, max_length, max_depth, gradient); break;
    case Topology::D4: selective_breaching_lindsay2016<Topology::D4>(work, max_length, max_depth, gradient); break;
    default: bad_enum("topology");
  }

  from_work<T>(work, out, no_data);
}



template<class T>
void breach_depressions_constrained(
  GridView<const T> dem, GridView<T> out, uint32_t max_length, double max_depth, NoData<T> no_data, Topology topology,
  double gradient
){
  if(!(max_depth>=0)){
    throw std::invalid_argument("The maximum depth must not be negative!");
  }
  check_grid(dem, "The DEM");
  check_same_size(dem, "The DEM", out, "the output");
  auto work = to_work<T>(dem, no_data, "The DEM", out);

  switch(topology){
    case Topology::D8: constrained_breaching_lindsay2016<Topology::D8>(work, max_length, max_depth, gradient); break;
    case Topology::D4: constrained_breaching_lindsay2016<Topology::D4>(work, max_length, max_depth, gradient); break;
    default: bad_enum("topology");
  }

  from_work<T>(work, out, no_data);
}



template<class T>
bool has_depressions(GridView<const T> dem, NoData<T> no_data, Topology topology){
  const auto work = to_work<T>(dem, no_data, "The DEM");

  switch(topology){
    case Topology::D8: return has_depressions_barnes2014<Topology::D8>(work);
    case Topology::D4: return has_depressions_barnes2014<Topology::D4>(work);
    default: bad_enum("topology");
  }
}



template<class T>
void resolve_flats(GridView<const T> dem, GridView<T> out, NoData<T> no_data){
  check_grid(dem, "The DEM");
  check_same_size(dem, "The DEM", out, "the output");
  auto work = to_work<T>(dem, no_data, "The DEM", out);
  resolve_flats_epsilon(work);
  from_work<T>(work, out, no_data);
}



template<class T>
void flow_proportions_d8(GridView<const T> dem, float *props, NoData<T> no_data){
  apportion<T>(dem, props, no_data, [](const auto &elevations, float *const out){ fm_d8(elevations, out); });
}

template<class T>
void flow_proportions_d4(GridView<const T> dem, float *props, NoData<T> no_data){
  apportion<T>(dem, props, no_data, [](const auto &elevations, float *const out){ fm_d4(elevations, out); });
}

template<class T>
void flow_proportions_rho8(GridView<const T> dem, float *props, NoData<T> no_data, uint64_t seed){
  apportion<T>(dem, props, no_data, [&](const auto &elevations, float *const out){ fm_rho8(elevations, out, seed); });
}

template<class T>
void flow_proportions_rho4(GridView<const T> dem, float *props, NoData<T> no_data, uint64_t seed){
  apportion<T>(dem, props, no_data, [&](const auto &elevations, float *const out){ fm_rho4(elevations, out, seed); });
}

template<class T>
void flow_proportions_dinf(GridView<const T> dem, float *props, NoData<T> no_data){
  apportion<T>(dem, props, no_data, [](const auto &elevations, float *const out){ fm_dinfinity(elevations, out); });
}

template<class T>
void flow_proportions_quinn(GridView<const T> dem, float *props, NoData<T> no_data){
  apportion<T>(dem, props, no_data, [](const auto &elevations, float *const out){ fm_quinn(elevations, out); });
}

template<class T>
void flow_proportions_holmgren(GridView<const T> dem, float *props, double exponent, NoData<T> no_data){
  check_exponent(exponent);
  apportion<T>(dem, props, no_data, [&](const auto &elevations, float *const out){ fm_holmgren(elevations, out, exponent); });
}

template<class T>
void flow_proportions_freeman(GridView<const T> dem, float *props, double exponent, NoData<T> no_data){
  check_exponent(exponent);
  apportion<T>(dem, props, no_data, [&](const auto &elevations, float *const out){ fm_freeman(elevations, out, exponent); });
}



void flow_accumulation(const float *props, GridView<double> accum, GridView<const double> weights){
  if(props==nullptr){
    throw std::invalid_argument("The proportions have no data!");
  }
  fill_weights(accum, weights);

  //The proportions may not have come from RichDEM, so make sure that they don't
  //send flow off of the grid. Only the edge has to be examined, so this is cheap.
  bool leaves_grid = false;
  const auto check = [&](const int64_t x, const int64_t y){
    const float *const p = props+9*(y*accum.width+x);
    if(p[0]!=NO_DATA_GEN){
      for(int n=1;n<=8;n++)
        leaves_grid = leaves_grid || p[n]>0;
    }
  };
  for(int64_t x=0;x<accum.width;x++){  check(x,0); check(x,accum.height-1); }
  for(int64_t y=0;y<accum.height;y++){ check(0,y); check(accum.width-1,y);  }
  if(leaves_grid){
    throw std::invalid_argument("Cells on the edge of the grid must not direct flow anywhere!");
  }

  auto wrapped = wrap(accum);
  flow_accumulation_in_place(props, wrapped);
}



void check_flow_proportions(const float *props, const int64_t width, const int64_t height){
  check_grid(GridView<const float>(props, width, height), "The flow proportions");

  bool not_finite = false;
  bool too_much   = false;

  #pragma omp parallel for reduction(||:not_finite) reduction(||:too_much)
  for(int64_t i=0;i<width*height;i++){
    const float *const p = props+9*i;
    bool   finite = std::isfinite(p[0]);
    double total  = 0;
    for(int n=1;n<=8;n++){
      finite = finite && std::isfinite(p[n]);
      total += std::max(p[n], 0.f);
    }
    not_finite = not_finite || !finite;
    too_much   = too_much   || (p[0]!=NO_DATA_GEN && total>1+1e-4);
  }

  if(not_finite){
    throw std::invalid_argument("The flow proportions contain infinite or NaN values!");
  }
  if(too_much){
    throw std::invalid_argument("The proportions of a cell's flow must not add up to more than 1!");
  }
}



template<class T>
void flow_directions_d8(GridView<const T> dem, GridView<uint8_t> flowdirs, NoData<T> no_data){
  const auto work = to_work<T>(dem, no_data, "The DEM");
  check_same_size(dem, "The DEM", flowdirs, "the flow directions");
  auto out = wrap(flowdirs);
  resolve_flats_flowdirs(work, out);
}



template<class T>
void flow_directions_least_cost(GridView<const T> dem, GridView<uint8_t> flowdirs, NoData<T> no_data){
  const auto work = to_work<T>(dem, no_data, "The DEM");
  check_same_size(dem, "The DEM", flowdirs, "the flow directions");
  auto out = wrap(flowdirs);
  out.set_all(FLOWDIR_NO_DATA);
  priority_flood_least_cost(work,
    [&](const int x, const int y){ out(x,y) = d8_flow_dir(work, x, y); }, //Off of the grid or into NoData
    [&](const int x, const int y, const int n){ out(x,y) = n; }
  );
}



template<class T>
int32_t watersheds(GridView<const T> dem, GridView<int32_t> labels, NoData<T> no_data){
  const auto work = to_work<T>(dem, no_data, "The DEM");
  check_same_size(dem, "The DEM", labels, "the labels");
  auto out = wrap(labels);
  out.set_all(WATERSHED_NO_DATA);
  int32_t count = 0;
  priority_flood_least_cost(work,
    [&](const int x, const int y){ out(x,y) = ++count; },
    [&](const int x, const int y, const int n){ out(x,y) = out(x+d8x[n], y+d8y[n]); }
  );
  return count;
}



template<class T>
void flow_accumulation_from_d8(GridView<const T> flowdirs, GridView<double> accum, NoData<T> no_data, GridView<const double> weights){
  check_grid(flowdirs, "The flow directions");
  check_same_size(flowdirs, "The flow directions", accum, "the accumulation");

  const auto nd     = std::optional<T>(no_data);
  const auto width  = flowdirs.width;
  const auto height = flowdirs.height;

  //Direction of the cell which receives flow from each cell, NO_FLOW if there isn't
  //one, or NO_DATA if the cell is NoData. The accumulation may overwrite the flow
  //directions, so this must hold everything which is needed from them.
  constexpr uint8_t NO_DATA = 255;
  std::vector<uint8_t> directions(flowdirs.size(), NO_FLOW);

  std::array<int64_t, 9> offsets;
  for(int n=0;n<=8;n++)
    offsets[n] = d8y[n]*width+d8x[n];

  for(int64_t y=0,i=0;y<height;y++)
  for(int64_t x=0;x<width;x++,i++){
    const T val = flowdirs.data[i];
    if(equals_no_data<T>(val, nd)){
      directions[i] = NO_DATA;
      continue;
    }
    check_direction(val);
    const int n      = static_cast<int>(val);
    const int64_t nx = x+d8x[n];
    const int64_t ny = y+d8y[n];
    if(n==NO_FLOW || nx<0 || ny<0 || nx>=width || ny>=height){
      continue;
    }
    if(equals_no_data<T>(flowdirs.data[i+offsets[n]], nd)){
      continue;
    }
    directions[i] = n;
  }

  fill_weights(accum, weights);

  pass_flow_downstream(accum.data, accum.size(),
    [&](const int64_t i){ return directions[i]==NO_DATA; },
    [&](const int64_t i, const auto func){
      if(directions[i]!=NO_FLOW && directions[i]!=NO_DATA){
        func(i+offsets[directions[i]], 1);
      }
    },
    "The flow directions"
  );
}



template<class T>
void slope(GridView<const T> dem, GridView<float> out, CellSize cell, NoData<T> no_data){
  attribute<T>(dem, out, cell, no_data, [](const auto &elevations, auto &result, const CellSize size){ ta_slope_riserun(elevations, result, size); });
}

template<class T>
void aspect(GridView<const T> dem, GridView<float> out, CellSize cell, NoData<T> no_data){
  attribute<T>(dem, out, cell, no_data, [](const auto &elevations, auto &result, const CellSize size){ ta_aspect(elevations, result, size); });
}

template<class T>
void curvature(GridView<const T> dem, GridView<float> out, double cell, NoData<T> no_data){
  attribute<T>(dem, out, CellSize{cell, cell}, no_data, [](const auto &elevations, auto &result, const CellSize size){ ta_curvature(elevations, result, size); });
}

template<class T>
void planform_curvature(GridView<const T> dem, GridView<float> out, double cell, NoData<T> no_data){
  attribute<T>(dem, out, CellSize{cell, cell}, no_data, [](const auto &elevations, auto &result, const CellSize size){ ta_planform_curvature(elevations, result, size); });
}

template<class T>
void profile_curvature(GridView<const T> dem, GridView<float> out, double cell, NoData<T> no_data){
  attribute<T>(dem, out, CellSize{cell, cell}, no_data, [](const auto &elevations, auto &result, const CellSize size){ ta_profile_curvature(elevations, result, size); });
}


template<class T>
void minimum_curvature(GridView<const T> dem, GridView<float> out, double cell, NoData<T> no_data){
  attribute<T>(dem, out, CellSize{cell, cell}, no_data, [](const auto &elevations, auto &result, const CellSize size){ ta_minimum_curvature(elevations, result, size); });
}

template<class T>
void maximum_curvature(GridView<const T> dem, GridView<float> out, double cell, NoData<T> no_data){
  attribute<T>(dem, out, CellSize{cell, cell}, no_data, [](const auto &elevations, auto &result, const CellSize size){ ta_maximum_curvature(elevations, result, size); });
}


template<class T>
double surface_area(GridView<const T> dem, CellSize cell, double z_scale, NoData<T> no_data){
  check_cell_size(cell);
  if(!std::isfinite(z_scale)){
    throw std::invalid_argument("The z-scale must be finite!");
  }
  return dem_surface_area(view_only<T>(dem, no_data, "The DEM"), cell, z_scale);
}

template<class T>
double perimeter(GridView<const T> dem, CellSize cell, NoData<T> no_data){
  check_cell_size(cell);
  return dem_perimeter(view_only<T>(dem, no_data, "The DEM"), cell);
}



void upslope_cells(const float *const props, GridView<const uint8_t> targets, GridView<uint8_t> upslope){
  if(props==nullptr){
    throw std::invalid_argument("The proportions have no data!");
  }
  check_grid(targets, "The targets");
  check_same_size(targets, "The targets", upslope, "the output");
  find_upslope_cells(targets, upslope, [&](const int64_t i, const int n){
    return props[9*i]!=NO_DATA_GEN && props[9*i+n]>0;
  });
}



template<class T>
void upslope_cells_from_d8(GridView<const T> flowdirs, GridView<const uint8_t> targets, GridView<uint8_t> upslope, NoData<T> no_data){
  check_grid(flowdirs, "The flow directions");
  check_same_size(flowdirs, "The flow directions", targets, "the targets");
  check_same_size(flowdirs, "The flow directions", upslope, "the output");
  const auto nd = std::optional<T>(no_data);
  for(int64_t i=0;i<flowdirs.size();i++){
    if(!equals_no_data<T>(flowdirs.data[i], nd)){
      check_direction(flowdirs.data[i]);
    }
  }
  find_upslope_cells(targets, upslope, [&](const int64_t i, const int n){
    return !equals_no_data<T>(flowdirs.data[i], nd) && flowdirs.data[i]==static_cast<T>(n);
  });
}



void topographic_wetness_index(
  GridView<const double> accum, GridView<const float> slope, GridView<float> out, CellSize cell, double min_slope
){
  if(!(min_slope>0) || !std::isfinite(min_slope)){
    throw std::invalid_argument("The minimum slope must be positive!");
  }
  topographic_index(accum, slope, out, cell, [&](const double area, const double gradient){
    return std::log(area/std::max(gradient, min_slope));
  });
}

void stream_power_index(GridView<const double> accum, GridView<const float> slope, GridView<float> out, CellSize cell){
  topographic_index(accum, slope, out, cell, [](const double area, const double gradient){ return area*gradient; });
}



void ocean_from_edge(GridView<const double> dem, GridView<uint8_t> ocean, double level, NoData<double> no_data){
  //NoData is lower than every level, so it's treated like any other ocean
  const auto work = to_work<double>(dem, no_data, "The DEM");
  check_same_size(dem, "The DEM", ocean, "the ocean");
  if(std::isnan(level)){
    throw std::invalid_argument("The level of the ocean must not be NaN!");
  }

  std::vector<int64_t> frontier;
  const auto visit = [&](const int64_t x, const int64_t y){
    const auto i = y*dem.width+x;
    if(ocean.data[i]==0 && work(i)<=level){
      ocean.data[i] = 1;
      frontier.push_back(i);
    }
  };

  for(int64_t i=0;i<dem.size();i++)
    ocean.data[i] = work.is_no_data(i);
  for(int64_t i=0;i<dem.size();i++)
    if(ocean.data[i]){
      frontier.push_back(i);
    }

  for(int64_t x=0;x<dem.width;x++){  visit(x,0); visit(x,dem.height-1); }
  for(int64_t y=0;y<dem.height;y++){ visit(0,y); visit(dem.width-1,y);  }

  while(!frontier.empty()){
    const auto c = frontier.back();
    frontier.pop_back();
    const auto cx = c%dem.width;
    const auto cy = c/dem.width;
    for(int n=1;n<=8;n++)
      if(work.in_grid(cx+d8x[n], cy+d8y[n])){
        visit(cx+d8x[n], cy+d8y[n]);
      }
  }
}



dephier::DepressionHierarchy<double> depression_hierarchy(
  GridView<const double> dem,
  GridView<const uint8_t> ocean,
  GridView<dephier::dh_label_t> labels,
  GridView<flowdir_t> flowdirs,
  NoData<double> no_data
){
  const auto work = to_work<double>(dem, no_data, "The DEM");
  check_same_size(dem, "The DEM", ocean,    "the ocean");
  check_same_size(dem, "The DEM", labels,   "the labels");
  check_same_size(dem, "The DEM", flowdirs, "the flow directions");

  int64_t ocean_cells = 0;
  for(int64_t i=0;i<dem.size();i++){
    const bool is_ocean = ocean.data[i]!=0 || work.is_no_data(i);
    labels.data[i]      = is_ocean ? dephier::OCEAN : dephier::NO_DEP;
    flowdirs.data[i]    = NO_FLOW;
    ocean_cells        += is_ocean;
  }
  if(ocean_cells==0){
    throw std::invalid_argument("At least one cell must be ocean!");
  }

  if(ocean_cells==dem.size()){ //There is nothing but ocean
    dephier::DepressionHierarchy<double> ret(1);
    ret[0].pit_elev = -std::numeric_limits<double>::infinity();
    return ret;
  }

  auto labels_out   = wrap(labels);
  auto flowdirs_out = wrap(flowdirs);
  return dephier::get_depression_hierarchy<double, Topology::D8>(work, labels_out, flowdirs_out);
}



void fill_spill_merge(
  GridView<const double> dem,
  GridView<const dephier::dh_label_t> labels,
  GridView<const flowdir_t> flowdirs,
  dephier::DepressionHierarchy<double> &hierarchy,
  GridView<double> wtd
){
  check_grid(dem, "The DEM");
  check_same_size(dem, "The DEM", labels,   "the labels");
  check_same_size(dem, "The DEM", flowdirs, "the flow directions");
  check_same_size(dem, "The DEM", wtd,      "the water table depth");
  for(int64_t i=0;i<dem.size();i++){
    if(labels.data[i]>=hierarchy.size()){
      throw std::invalid_argument("The labels don't belong to this depression hierarchy!");
    }
    if(flowdirs.data[i]<0 || flowdirs.data[i]>8){
      throw std::invalid_argument("Flow directions must be in the range 0-8!");
    }
    if(labels.data[i]==dephier::OCEAN && flowdirs.data[i]==NO_FLOW){
      wtd.data[i] = 0;
    } else if(!std::isfinite(wtd.data[i])){
      throw std::invalid_argument("The water table depth contains infinite or NaN values!");
    }
  }

  const Array2D<double>              dem_in     (const_cast<double*>(dem.data),                   dem.width, dem.height);
  const Array2D<dephier::dh_label_t> labels_in  (const_cast<dephier::dh_label_t*>(labels.data),   dem.width, dem.height);
  const Array2D<flowdir_t>           flowdirs_in(const_cast<flowdir_t*>(flowdirs.data),           dem.width, dem.height);
  auto wtd_out = wrap(wtd);
  dephier::fill_spill_merge(dem_in, labels_in, flowdirs_in, hierarchy, wtd_out);
}



#define RICHDEM_INSTANTIATE(T)                                                                                             \
  template void   fill_depressions            <T>(GridView<const T>, GridView<T>, NoData<T>, Topology);                    \
  template void   fill_small_depressions      <T>(GridView<const T>, GridView<T>, uint64_t, NoData<T>, Topology);          \
  template void   breach_depressions            <T>(GridView<const T>, GridView<T>, NoData<T>, Topology, double); \
  template void   breach_depressions_selective  <T>(GridView<const T>, GridView<T>, uint32_t, double, NoData<T>, Topology, double); \
  template void   breach_depressions_constrained<T>(GridView<const T>, GridView<T>, uint32_t, double, NoData<T>, Topology, double); \
  template bool   has_depressions             <T>(GridView<const T>, NoData<T>, Topology);                                 \
  template void   flow_proportions_d8         <T>(GridView<const T>, float*, NoData<T>);                                   \
  template void   flow_proportions_d4         <T>(GridView<const T>, float*, NoData<T>);                                   \
  template void   flow_proportions_rho8       <T>(GridView<const T>, float*, NoData<T>, uint64_t);                         \
  template void   flow_proportions_rho4       <T>(GridView<const T>, float*, NoData<T>, uint64_t);                         \
  template void   flow_proportions_dinf       <T>(GridView<const T>, float*, NoData<T>);                                   \
  template void   flow_proportions_quinn      <T>(GridView<const T>, float*, NoData<T>);                                   \
  template void   flow_proportions_holmgren   <T>(GridView<const T>, float*, double, NoData<T>);                           \
  template void   flow_proportions_freeman    <T>(GridView<const T>, float*, double, NoData<T>);                           \
  template void   flow_directions_d8          <T>(GridView<const T>, GridView<uint8_t>, NoData<T>);                        \
  template void   flow_directions_least_cost  <T>(GridView<const T>, GridView<uint8_t>, NoData<T>);                        \
  template int32_t watersheds                 <T>(GridView<const T>, GridView<int32_t>, NoData<T>);                        \
  template void   upslope_cells_from_d8       <T>(GridView<const T>, GridView<const uint8_t>, GridView<uint8_t>, NoData<T>); \
  template void   flow_accumulation_from_d8   <T>(GridView<const T>, GridView<double>, NoData<T>, GridView<const double>); \
  template void   slope                       <T>(GridView<const T>, GridView<float>, CellSize, NoData<T>);                \
  template void   aspect                      <T>(GridView<const T>, GridView<float>, CellSize, NoData<T>);                \
  template double surface_area                <T>(GridView<const T>, CellSize, double, NoData<T>);                         \
  template double perimeter                   <T>(GridView<const T>, CellSize, NoData<T>);                                 \
  template void   curvature                   <T>(GridView<const T>, GridView<float>, double, NoData<T>);                  \
  template void   planform_curvature          <T>(GridView<const T>, GridView<float>, double, NoData<T>);                  \
  template void   profile_curvature           <T>(GridView<const T>, GridView<float>, double, NoData<T>);                  \
  template void   minimum_curvature           <T>(GridView<const T>, GridView<float>, double, NoData<T>);                  \
  template void   maximum_curvature           <T>(GridView<const T>, GridView<float>, double, NoData<T>);

RICHDEM_INSTANTIATE(float)
RICHDEM_INSTANTIATE(double)
RICHDEM_INSTANTIATE(int8_t)
RICHDEM_INSTANTIATE(int16_t)
RICHDEM_INSTANTIATE(int32_t)
RICHDEM_INSTANTIATE(int64_t)
RICHDEM_INSTANTIATE(uint8_t)
RICHDEM_INSTANTIATE(uint16_t)
RICHDEM_INSTANTIATE(uint32_t)
RICHDEM_INSTANTIATE(uint64_t)

#define RICHDEM_INSTANTIATE_FLOATING(T)                                                                    \
  template void fill_depressions_epsilon<T>(GridView<const T>, GridView<T>, NoData<T>, Topology);         \
  template void resolve_flats           <T>(GridView<const T>, GridView<T>, NoData<T>);

RICHDEM_INSTANTIATE_FLOATING(float)
RICHDEM_INSTANTIATE_FLOATING(double)

}
