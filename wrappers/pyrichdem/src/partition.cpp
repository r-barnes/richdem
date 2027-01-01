// NumPy bindings for the Python-independent partitioning core.
#include <memory>
#include <pybind11/numpy.h>
#include <pybind11/pybind11.h>

#include <richdem/partitioning/partitioning.hpp>

namespace py = pybind11;
using namespace richdem;

namespace {
template<class T>
std::span<const T> view(const py::array& a) {
    return {static_cast<const T*>(a.data()), static_cast<size_t>(a.size())};
}

PartitionMask mask_view(const py::object& obj, bool exclude, const py::array& dirs) {
    if (obj.is_none()) return {};
    auto a = py::cast<py::array>(obj);
    if (!(a.flags() & py::array::c_style))
        throw std::invalid_argument("expected contiguous mask");
    if (a.ndim() == 1 && a.dtype().kind() == 'u' && a.itemsize() == sizeof(PartitionIndex)
        && a.dtype().attr("isnative").cast<bool>() && a.attr("flags").attr("aligned").cast<bool>())
        return PartitionMask(view<PartitionIndex>(a), exclude);
    if (a.ndim() != 2 || a.shape(0) != dirs.shape(0) || a.shape(1) != dirs.shape(1)
        || a.dtype().kind() != 'b' || a.itemsize() != sizeof(uint8_t))
        throw std::invalid_argument("invalid mask array");
    return PartitionMask(view<uint8_t>(a), exclude);
}

// Transfer vector ownership to NumPy; do not copy a full label raster.
template<class T, class V>
py::array_t<T> move_array(std::vector<V> values, std::vector<py::ssize_t> shape) {
    if (values.empty()) return py::array_t<T>(shape);
    auto owner = std::make_unique<std::vector<V>>(std::move(values));
    auto* data = reinterpret_cast<T*>(owner->data());
    py::capsule capsule(owner.get(), [](void* p) {
        delete static_cast<std::vector<V>*>(p);
    });
    owner.release();
    return py::array_t<T>(shape, data, capsule);
}

py::tuple partition(py::array_t<uint8_t> dirs, PartitionIndex q, int nodata,
                    py::object weights, py::object partition_mask,
                    bool partition_exclude, py::object divider_mask,
                    bool divider_exclude, int objective, bool return_labels,
                    py::object root_cell) {
    if (dirs.ndim() != 2 || !(dirs.flags() & py::array::c_style))
        throw std::invalid_argument("expected contiguous 2D directions");
    auto domain = mask_view(partition_mask, partition_exclude, dirs);
    auto dividers = mask_view(divider_mask, divider_exclude, dirs);
    auto directions = view<uint8_t>(dirs);
    const size_t rows = dirs.shape(0), cols = dirs.shape(1);
    std::optional<PartitionIndex> outlet;
    if (!root_cell.is_none()) outlet = root_cell.cast<PartitionIndex>();
    auto solve = [&](auto values) {
        // Inputs are borrowed and must not be mutated during the call.
        py::gil_scoped_release release;
        return partition_detail::partition_from_d8(
            directions, rows, cols, q, static_cast<partition_detail::PartitionObjective>(objective),
            values, nodata, domain, dividers, return_labels, [] {
                py::gil_scoped_acquire acquire;
                if (PyErr_CheckSignals() != 0) throw py::error_already_set();
            }, outlet);
    };
    PartitionResult result;
    if (weights.is_none()) {
        result = solve(std::span<const PartitionWeight>{});
    } else {
        auto a = py::cast<py::array>(weights);
        if (!(a.flags() & py::array::c_style) || !a.dtype().attr("isnative").cast<bool>()
            || !a.attr("flags").attr("aligned").cast<bool>() || a.ndim() != 2
            || a.shape(0) != dirs.shape(0) || a.shape(1) != dirs.shape(1))
            throw std::invalid_argument("invalid weight array");
        const auto kind = a.dtype().kind();
        const auto size = a.itemsize();
        if (kind == 'f' && size == 4) result = solve(view<float>(a));
        else if (kind == 'f' && size == 8) result = solve(view<double>(a));
        else if (kind == 'u' && size == 1) result = solve(view<uint8_t>(a));
        else if (kind == 'u' && size == 2) result = solve(view<uint16_t>(a));
        else if (kind == 'u' && size == 4) result = solve(view<uint32_t>(a));
        else if (kind == 'u' && size == 8) result = solve(view<uint64_t>(a));
        else if (kind == 'i' && size == 1) result = solve(view<int8_t>(a));
        else if (kind == 'i' && size == 2) result = solve(view<int16_t>(a));
        else if (kind == 'i' && size == 4) result = solve(view<int32_t>(a));
        else if (kind == 'i' && size == 8) result = solve(view<int64_t>(a));
        else throw std::invalid_argument("unsupported weight dtype");
    }
    py::object labels = py::none();
    if (return_labels)
        labels = move_array<int32_t>(std::move(result.labels), {dirs.shape(0), dirs.shape(1)});
    static_assert(sizeof(PartitionEdge) == 2 * sizeof(PartitionIndex));
    py::ssize_t cuts = result.cut_edges.size(), parts = result.partition_weights.size();
    auto edges = move_array<PartitionIndex>(std::move(result.cut_edges), {cuts, 2});
    auto masses = move_array<PartitionWeight>(std::move(result.partition_weights), {parts});
    const auto& value = result.objective_value;
    return py::make_tuple(labels, edges, masses, result.weight_exponent,
                          py::make_tuple(value.whole_hi, value.whole_lo,
                                         value.remainder, value.denominator, value.exponent));
}
}  // namespace

PYBIND11_MODULE(_partition, m) {
    m.def("partition", &partition);
}
