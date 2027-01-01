//Python bindings for richdem/interface.hpp. These accept and return plain NumPy
//arrays. Anything which is more easily done in Python, such as translating the
//names of methods, is done in richdem/__init__.py.
#include <richdem/common/version.hpp>
#include <richdem/interface.hpp>
#include <richdem/terrain_generation.hpp>

#include <pybind11/numpy.h>
#include <pybind11/pybind11.h>
#include <pybind11/stl.h>
#include <pybind11/stl_bind.h>

#include <cstdint>
#include <optional>
#include <string>

namespace py = pybind11;
using namespace richdem;

using Depressions = dephier::DepressionHierarchy<double>;

//Depressions are modified in-place, so they mustn't be copied to a list
PYBIND11_MAKE_OPAQUE(Depressions)

namespace {

//A contiguous, row-major array whose elements are aligned in memory. NumPy makes a
//copy if it's given anything else.
template<class T>
using CArray = py::array_t<T, py::array::c_style | py::array::forcecast | py::detail::npy_api::NPY_ARRAY_ALIGNED_>;

///Reading an unaligned number is undefined behaviour, so make sure that CArray works
template<class T>
const T* aligned_data(const CArray<T> &arr){
  if(reinterpret_cast<std::uintptr_t>(arr.data())%alignof(T)!=0){
    throw std::runtime_error("An array isn't aligned! This is a bug in RichDEM.");
  }
  return arr.data();
}

template<class T>
GridView<const T> view(const CArray<T> &arr){
  if(arr.ndim()!=2){
    throw std::invalid_argument("Expected a two-dimensional array!");
  }
  return {aligned_data(arr), arr.shape(1), arr.shape(0)};
}

template<class T>
GridView<T> mutable_view(py::array_t<T> &arr){
  return {arr.mutable_data(), arr.shape(1), arr.shape(0)};
}

template<class T>
py::array_t<T> new_grid(const py::array &like){
  if(like.ndim()!=2){
    throw std::invalid_argument("Expected a two-dimensional array!");
  }
  return py::array_t<T>({like.shape(0), like.shape(1)});
}

template<class T>
std::optional<T> to_no_data(const py::object &no_data){
  if(no_data.is_none()){
    return std::nullopt;
  }
  return no_data.cast<T>();
}

//Calls func(array, no_data) with the array as its native type
template<class F>
py::object dispatch(const py::array &arr, const py::object &no_data, F func){
  const auto go = [&](auto tag) -> py::object {
    using T = decltype(tag);
    return func(CArray<T>::ensure(arr), to_no_data<T>(no_data));
  };
  const auto kind = arr.dtype().kind();
  const auto size = arr.dtype().itemsize();
  if(kind=='f'){
    if(size==4){
      return go(float());
    }
    if(size==8){
      return go(double());
    }
  } else if(kind=='i'){
    if(size==1){
      return go(int8_t());
    }
    if(size==2){
      return go(int16_t());
    }
    if(size==4){
      return go(int32_t());
    }
    if(size==8){
      return go(int64_t());
    }
  } else if(kind=='u'){
    if(size==1){
      return go(uint8_t());
    }
    if(size==2){
      return go(uint16_t());
    }
    if(size==4){
      return go(uint32_t());
    }
    if(size==8){
      return go(uint64_t());
    }
  }
  throw py::type_error("Unsupported data type '"+py::str(arr.dtype()).cast<std::string>()+"'!");
}

//Gets the type of the cells from a CArray
template<class A>
using CellType = typename std::decay_t<A>::value_type;

const float* proportions_view(const CArray<float> &props){
  if(props.ndim()!=3 || props.shape(2)!=9){
    throw std::invalid_argument("The flow proportions must have the shape (height, width, 9)!");
  }
  return aligned_data(props);
}

using MaybeWeights = std::optional<CArray<double>>;

GridView<const double> weights_view(const MaybeWeights &weights){
  return weights ? view(*weights) : GridView<const double>();
}

}

///Calculates flow proportions using `metric(dem, props, no_data)`
template<class F>
py::object apportion(const py::array &dem, const py::object &no_data, const F &metric){
  return dispatch(dem, no_data, [&](const auto &in, const auto &nd) -> py::object {
    const auto iv = view(in);
    py::array_t<float> props({in.shape(0), in.shape(1), py::ssize_t(9)});
    float *const pv = props.mutable_data();
    { py::gil_scoped_release release; metric(iv, pv, nd); }
    return props;
  });
}

///Calculates a terrain attribute using `calculate(dem, out, no_data)`
template<class F>
py::object attribute(const py::array &dem, const py::object &no_data, const F &calculate){
  return dispatch(dem, no_data, [&](const auto &in, const auto &nd) -> py::object {
    auto out = new_grid<float>(in);
    const auto iv = view(in);
    const auto ov = mutable_view(out);
    { py::gil_scoped_release release; calculate(iv, ov, nd); }
    return out;
  });
}

///Generates elevations using `calculate(dem, out, no_data)`, which only accepts
///floating-point types
template<class F>
py::object floating(const py::array &dem, const py::object &no_data, const F &calculate){
  return dispatch(dem, no_data, [&](const auto &in, const auto &nd) -> py::object {
    using T = CellType<decltype(in)>;
    if constexpr(std::is_floating_point_v<T>){
      auto out = new_grid<T>(in);
      const auto iv = view(in);
      const auto ov = mutable_view(out);
      { py::gil_scoped_release release; calculate(iv, ov, nd); }
      return out;
    } else {
      throw std::invalid_argument("This function requires floating-point elevations!");
    }
  });
}

PYBIND11_MODULE(_richdem, m) {
  m.doc() = "Internal library used by RichDEM for calculations";

  m.attr("version")      = RICHDEM_VERSION;
  m.attr("git_hash")     = rd_hash();
  m.attr("compile_time") = rd_compile_time();

  py::enum_<Topology>(m, "Topology")
    .value("D8", Topology::D8)
    .value("D4", Topology::D4);

  m.def("fill_depressions", [](const py::array &dem, const py::object &no_data, Topology topology){
    return dispatch(dem, no_data, [&](const auto &in, const auto &nd) -> py::object {
      using T = CellType<decltype(in)>;
      auto out = new_grid<T>(in);
      const auto iv = view(in);
      const auto ov = mutable_view(out);
      { py::gil_scoped_release release; fill_depressions<T>(iv, ov, nd, topology); }
      return out;
    });
  });

  m.def("fill_depressions_epsilon", [](const py::array &dem, const py::object &no_data, Topology topology){
    return floating(dem, no_data, [&](const auto &iv, const auto &ov, const auto &nd){ fill_depressions_epsilon(iv, ov, nd, topology); });
  });

  m.def("breach_depressions", [](const py::array &dem, const py::object &no_data, Topology topology, double gradient){
    return dispatch(dem, no_data, [&](const auto &in, const auto &nd) -> py::object {
      using T = CellType<decltype(in)>;
      auto out = new_grid<T>(in);
      const auto iv = view(in);
      const auto ov = mutable_view(out);
      { py::gil_scoped_release release; breach_depressions<T>(iv, ov, nd, topology, gradient); }
      return out;
    });
  });

  m.def("fill_small_depressions", [](const py::array &dem, uint64_t max_size, const py::object &no_data, Topology topology){
    return dispatch(dem, no_data, [&](const auto &in, const auto &nd) -> py::object {
      using T = CellType<decltype(in)>;
      auto out = new_grid<T>(in);
      const auto iv = view(in);
      const auto ov = mutable_view(out);
      { py::gil_scoped_release release; fill_small_depressions<T>(iv, ov, max_size, nd, topology); }
      return out;
    });
  });

  m.def("breach_depressions_selective", [](const py::array &dem, uint32_t max_length, double max_depth, const py::object &no_data, Topology topology, double gradient){
    return dispatch(dem, no_data, [&](const auto &in, const auto &nd) -> py::object {
      using T = CellType<decltype(in)>;
      auto out = new_grid<T>(in);
      const auto iv = view(in);
      const auto ov = mutable_view(out);
      { py::gil_scoped_release release; breach_depressions_selective<T>(iv, ov, max_length, max_depth, nd, topology, gradient); }
      return out;
    });
  });

  m.def("breach_depressions_constrained", [](const py::array &dem, uint32_t max_length, double max_depth, const py::object &no_data, Topology topology, double gradient){
    return dispatch(dem, no_data, [&](const auto &in, const auto &nd) -> py::object {
      using T = CellType<decltype(in)>;
      auto out = new_grid<T>(in);
      const auto iv = view(in);
      const auto ov = mutable_view(out);
      { py::gil_scoped_release release; breach_depressions_constrained<T>(iv, ov, max_length, max_depth, nd, topology, gradient); }
      return out;
    });
  });

  m.def("has_depressions", [](const py::array &dem, const py::object &no_data, Topology topology){
    return dispatch(dem, no_data, [&](const auto &in, const auto &nd) -> py::object {
      using T = CellType<decltype(in)>;
      const auto iv = view(in);
      bool ret;
      { py::gil_scoped_release release; ret = has_depressions<T>(iv, nd, topology); }
      return py::bool_(ret);
    });
  });

  m.def("resolve_flats", [](const py::array &dem, const py::object &no_data){
    return floating(dem, no_data, [&](const auto &iv, const auto &ov, const auto &nd){ resolve_flats(iv, ov, nd); });
  });

  m.def("flow_proportions_d8", [](const py::array &dem, const py::object &no_data){
    return apportion(dem, no_data, [&](const auto &iv, float *pv, const auto &nd){ flow_proportions_d8(iv, pv, nd); });
  });
  m.def("flow_proportions_d4", [](const py::array &dem, const py::object &no_data){
    return apportion(dem, no_data, [&](const auto &iv, float *pv, const auto &nd){ flow_proportions_d4(iv, pv, nd); });
  });
  m.def("flow_proportions_rho8", [](const py::array &dem, const py::object &no_data, uint64_t seed){
    return apportion(dem, no_data, [&](const auto &iv, float *pv, const auto &nd){ flow_proportions_rho8(iv, pv, nd, seed); });
  });
  m.def("flow_proportions_rho4", [](const py::array &dem, const py::object &no_data, uint64_t seed){
    return apportion(dem, no_data, [&](const auto &iv, float *pv, const auto &nd){ flow_proportions_rho4(iv, pv, nd, seed); });
  });
  m.def("flow_proportions_dinf", [](const py::array &dem, const py::object &no_data){
    return apportion(dem, no_data, [&](const auto &iv, float *pv, const auto &nd){ flow_proportions_dinf(iv, pv, nd); });
  });
  m.def("flow_proportions_quinn", [](const py::array &dem, const py::object &no_data){
    return apportion(dem, no_data, [&](const auto &iv, float *pv, const auto &nd){ flow_proportions_quinn(iv, pv, nd); });
  });
  m.def("flow_proportions_holmgren", [](const py::array &dem, double exponent, const py::object &no_data){
    return apportion(dem, no_data, [&](const auto &iv, float *pv, const auto &nd){ flow_proportions_holmgren(iv, pv, exponent, nd); });
  });
  m.def("flow_proportions_freeman", [](const py::array &dem, double exponent, const py::object &no_data){
    return apportion(dem, no_data, [&](const auto &iv, float *pv, const auto &nd){ flow_proportions_freeman(iv, pv, exponent, nd); });
  });

  m.def("check_flow_proportions", [](const CArray<float> &props){
    const float *const pv = proportions_view(props);
    const auto width  = props.shape(1);
    const auto height = props.shape(0);
    { py::gil_scoped_release release; check_flow_proportions(pv, width, height); }
  });

  m.def("flow_accumulation", [](const CArray<float> &props, const MaybeWeights &weights){
    const float *const pv = proportions_view(props);
    py::array_t<double> accum({props.shape(0), props.shape(1)});
    const auto av = mutable_view(accum);
    const auto wv = weights_view(weights);
    { py::gil_scoped_release release; flow_accumulation(pv, av, wv); }
    return accum;
  });

  m.def("flow_accumulation_from_d8", [](const py::array &flowdirs, const py::object &no_data, const MaybeWeights &weights){
    return dispatch(flowdirs, no_data, [&](const auto &in, const auto &nd) -> py::object {
      using T = CellType<decltype(in)>;
      auto accum = new_grid<double>(in);
      const auto iv = view(in);
      const auto av = mutable_view(accum);
      const auto wv = weights_view(weights);
      { py::gil_scoped_release release; flow_accumulation_from_d8<T>(iv, av, nd, wv); }
      return accum;
    });
  });

  m.def("flow_directions_d8", [](const py::array &dem, const py::object &no_data){
    return dispatch(dem, no_data, [&](const auto &in, const auto &nd) -> py::object {
      auto flowdirs = new_grid<uint8_t>(in);
      const auto iv = view(in);
      const auto fv = mutable_view(flowdirs);
      { py::gil_scoped_release release; flow_directions_d8(iv, fv, nd); }
      return flowdirs;
    });
  });

  m.def("flow_directions_least_cost", [](const py::array &dem, const py::object &no_data){
    return dispatch(dem, no_data, [&](const auto &in, const auto &nd) -> py::object {
      auto flowdirs = new_grid<uint8_t>(in);
      const auto iv = view(in);
      const auto fv = mutable_view(flowdirs);
      { py::gil_scoped_release release; flow_directions_least_cost(iv, fv, nd); }
      return flowdirs;
    });
  });

  m.def("watersheds", [](const py::array &dem, const py::object &no_data){
    return dispatch(dem, no_data, [&](const auto &in, const auto &nd) -> py::object {
      auto labels = new_grid<int32_t>(in);
      const auto iv = view(in);
      const auto lv = mutable_view(labels);
      { py::gil_scoped_release release; watersheds(iv, lv, nd); }
      return labels;
    });
  });

  m.def("upslope_cells", [](const CArray<float> &props, const CArray<uint8_t> &targets){
    const float *const pv = proportions_view(props);
    const auto tv = view(targets);
    if(props.shape(0)!=targets.shape(0) || props.shape(1)!=targets.shape(1)){
      throw std::invalid_argument("The flow proportions and the targets have different dimensions!");
    }
    auto upslope = new_grid<uint8_t>(targets);
    const auto uv = mutable_view(upslope);
    { py::gil_scoped_release release; upslope_cells(pv, tv, uv); }
    return upslope;
  });

  m.def("upslope_cells_from_d8", [](const py::array &flowdirs, const CArray<uint8_t> &targets, const py::object &no_data){
    return dispatch(flowdirs, no_data, [&](const auto &in, const auto &nd) -> py::object {
      using T = CellType<decltype(in)>;
      auto upslope = new_grid<uint8_t>(in);
      const auto iv = view(in);
      const auto tv = view(targets);
      const auto uv = mutable_view(upslope);
      { py::gil_scoped_release release; upslope_cells_from_d8<T>(iv, tv, uv, nd); }
      return upslope;
    });
  });

  m.def("topographic_wetness_index", [](const CArray<double> &accum, const CArray<float> &slope, double cell_x, double cell_y, double min_slope){
    auto out = new_grid<float>(accum);
    const auto av = view(accum);
    const auto sv = view(slope);
    const auto ov = mutable_view(out);
    { py::gil_scoped_release release; topographic_wetness_index(av, sv, ov, CellSize{cell_x, cell_y}, min_slope); }
    return out;
  });

  m.def("stream_power_index", [](const CArray<double> &accum, const CArray<float> &slope, double cell_x, double cell_y){
    auto out = new_grid<float>(accum);
    const auto av = view(accum);
    const auto sv = view(slope);
    const auto ov = mutable_view(out);
    { py::gil_scoped_release release; stream_power_index(av, sv, ov, CellSize{cell_x, cell_y}); }
    return out;
  });

  m.def("surface_area", [](const py::array &dem, double cell_x, double cell_y, double z_scale, const py::object &no_data){
    return dispatch(dem, no_data, [&](const auto &in, const auto &nd) -> py::object {
      const auto iv = view(in);
      double ret;
      { py::gil_scoped_release release; ret = surface_area(iv, CellSize{cell_x, cell_y}, z_scale, nd); }
      return py::float_(ret);
    });
  });

  m.def("perimeter", [](const py::array &dem, double cell_x, double cell_y, const py::object &no_data){
    return dispatch(dem, no_data, [&](const auto &in, const auto &nd) -> py::object {
      const auto iv = view(in);
      double ret;
      { py::gil_scoped_release release; ret = perimeter(iv, CellSize{cell_x, cell_y}, nd); }
      return py::float_(ret);
    });
  });

  m.def("slope", [](const py::array &dem, double cell_x, double cell_y, const py::object &no_data){
    return attribute(dem, no_data, [&](const auto &iv, const auto &ov, const auto &nd){ slope(iv, ov, CellSize{cell_x, cell_y}, nd); });
  });
  m.def("aspect", [](const py::array &dem, double cell_x, double cell_y, const py::object &no_data){
    return attribute(dem, no_data, [&](const auto &iv, const auto &ov, const auto &nd){ aspect(iv, ov, CellSize{cell_x, cell_y}, nd); });
  });
  m.def("curvature", [](const py::array &dem, double cell, const py::object &no_data){
    return attribute(dem, no_data, [&](const auto &iv, const auto &ov, const auto &nd){ curvature(iv, ov, cell, nd); });
  });
  m.def("planform_curvature", [](const py::array &dem, double cell, const py::object &no_data){
    return attribute(dem, no_data, [&](const auto &iv, const auto &ov, const auto &nd){ planform_curvature(iv, ov, cell, nd); });
  });
  m.def("profile_curvature", [](const py::array &dem, double cell, const py::object &no_data){
    return attribute(dem, no_data, [&](const auto &iv, const auto &ov, const auto &nd){ profile_curvature(iv, ov, cell, nd); });
  });
  m.def("minimum_curvature", [](const py::array &dem, double cell, const py::object &no_data){
    return attribute(dem, no_data, [&](const auto &iv, const auto &ov, const auto &nd){ minimum_curvature(iv, ov, cell, nd); });
  });
  m.def("maximum_curvature", [](const py::array &dem, double cell, const py::object &no_data){
    return attribute(dem, no_data, [&](const auto &iv, const auto &ov, const auto &nd){ maximum_curvature(iv, ov, cell, nd); });
  });

  m.def("perlin_terrain", [](const uint32_t size, const uint32_t seed){
    py::array_t<double> out({size, size});
    Array2D<double> wrapped(out.mutable_data(), size, size);
    generate_perlin_terrain(wrapped, seed);
    return out;
  });

  m.attr("NO_VALUE") = dephier::NO_VALUE;
  m.attr("OCEAN")    = dephier::OCEAN;

  using Dep = dephier::Depression<double>;
  py::class_<Dep>(m, "Depression", "A depression, which may contain smaller depressions. Properties which don't apply have the value NO_VALUE.")
    .def(py::init<>())
    .def_readonly("pit_cell",        &Dep::pit_cell,        "Flat index of the lowest cell in the depression. If several cells are equally low, one of them is chosen arbitrarily.")
    .def_readonly("out_cell",        &Dep::out_cell,        "Flat index of the outlet cell. If there are several outlets at the same elevation, one of them is chosen arbitrarily.")
    .def_readonly("parent",          &Dep::parent,          "Depression which will contain the overflow if both this depression and its neighbour fill up.")
    .def_readonly("odep",            &Dep::odep,            "Depression into which this one overflows. Usually its neighbour, but sometimes the ocean.")
    .def_readonly("geolink",         &Dep::geolink,         "Leaf depression which initially receives this depression's overflow.")
    .def_readonly("pit_elev",        &Dep::pit_elev,        "Elevation of the pit cell.")
    .def_readonly("out_elev",        &Dep::out_elev,        "Elevation of the outlet cell.")
    .def_readonly("lchild",          &Dep::lchild,          "One of the depression's two children, if it has any.")
    .def_readonly("rchild",          &Dep::rchild,          "One of the depression's two children, if it has any.")
    .def_readonly("ocean_parent",    &Dep::ocean_parent,    "Whether the parent is the ocean or a depression that links to the ocean.")
    .def_readonly("ocean_linked",    &Dep::ocean_linked,    "Depressions which reach the ocean by way of this one, but aren't its children. For instance, a depression atop a cliff which spills into this one.")
    .def_readonly("dep_label",       &Dep::dep_label,       "The depression's own label.")
    .def_readonly("cell_count",      &Dep::cell_count,      "Number of cells within the depression and its children.")
    .def_readonly("dep_vol",         &Dep::dep_vol,         "Volume of the depression and its children.")
    .def_readonly("water_vol",       &Dep::water_vol,       "Volume of water within the depression and its children.")
    .def_readonly("total_elevation", &Dep::total_elevation, "Sum of the elevations of the cells within the depression and its children.");

  py::class_<Depressions>(m, "Depressions", "An immutable sequence of depressions. A depression's label is its index.")
    .def("__len__", [](const Depressions &d){ return d.size(); })
    .def("__getitem__", [](const Depressions &d, py::ssize_t i) -> const Dep& {
      if(i<0){
        i += d.size();
      }
      if(i<0 || i>=static_cast<py::ssize_t>(d.size())){
        throw py::index_error("There is no such depression!");
      }
      return d[i];
    }, py::return_value_policy::reference_internal);

  m.def("ocean_from_edge", [](const CArray<double> &dem, double level, std::optional<double> no_data){
    auto ocean = new_grid<uint8_t>(dem);
    const auto dv = view(dem);
    const auto ov = mutable_view(ocean);
    { py::gil_scoped_release release; ocean_from_edge(dv, ov, level, no_data); }
    return ocean;
  });

  m.def("depression_hierarchy", [](const CArray<double> &dem, const CArray<uint8_t> &ocean, std::optional<double> no_data){
    auto labels   = new_grid<dephier::dh_label_t>(dem);
    auto flowdirs = new_grid<flowdir_t>(dem);
    const auto dv = view(dem);
    const auto ov = view(ocean);
    const auto lv = mutable_view(labels);
    const auto fv = mutable_view(flowdirs);
    Depressions deps;
    { py::gil_scoped_release release; deps = depression_hierarchy(dv, ov, lv, fv, no_data); }
    return py::make_tuple(std::move(deps), labels, flowdirs);
  });

  m.def("fill_spill_merge", [](const CArray<double> &dem, const CArray<dephier::dh_label_t> &labels, const CArray<flowdir_t> &flowdirs, Depressions &deps, const CArray<double> &wtd){
    auto out = new_grid<double>(wtd);
    std::copy(wtd.data(), wtd.data()+wtd.size(), out.mutable_data());
    const auto dv = view(dem);
    const auto lv = view(labels);
    const auto fv = view(flowdirs);
    const auto ov = mutable_view(out);
    { py::gil_scoped_release release; fill_spill_merge(dv, lv, fv, deps, ov); }
    return out;
  });
}
