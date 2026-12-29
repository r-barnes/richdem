#pragma once

#include <richdem/common/array2d.hpp>
#include <richdem/interface.hpp>

#include <optional>

// These pass grids to the functions of richdem/interface.hpp

template <class T>
richdem::GridView<T> view(richdem::Array2D<T>& grid) {
  return {grid.data(), grid.width(), grid.height()};
}

template <class T>
richdem::GridView<const T> view(const richdem::Array2D<T>& grid) {
  return {grid.data(), grid.width(), grid.height()};
}

template <class T>
std::optional<T> no_data(const richdem::Array2D<T>& grid) {
  if (grid.has_no_data()) {
    return grid.no_data();
  }
  return std::nullopt;
}
