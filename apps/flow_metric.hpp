#pragma once

#include <richdem/interface.hpp>
#include <richdem/ui/cli_options.hpp>

#include <cstdint>
#include <optional>
#include <random>
#include <stdexcept>
#include <string>
#include <vector>

#include "views.hpp"

// A flow metric chosen by the user, along with its options
struct FlowMetric {
  std::string method;
  std::optional<double> exponent;
  std::optional<uint64_t> seed;
};

// Adds options which set `metric`
inline CLI::Option* add_flow_metric(CLI::App& app, FlowMetric& metric, const std::string& description) {
  const auto option = app.add_option("-m,--method", metric.method, description)
                          ->check(CLI::IsMember({"D8", "D4", "Rho8", "Rho4", "Dinf", "Quinn", "Holmgren", "Freeman"}));
  app.add_option(
      "-e,--exponent", metric.exponent, "Required by Holmgren (suggested: 4-6) and Freeman (suggested: 1.1)");
  app.add_option("-s,--seed", metric.seed, "Used by Rho8 and Rho4. Random if it isn't given");

  app.callback([&metric]() {
    const auto& method       = metric.method;
    const std::string name   = method.empty() ? "The default method" : method;
    const bool uses_exponent = method == "Holmgren" || method == "Freeman";
    const bool uses_seed     = method == "Rho8" || method == "Rho4";
    if (uses_exponent && !metric.exponent) {
      throw CLI::ValidationError("--exponent", name + " requires this");
    }
    if (metric.exponent && !uses_exponent) {
      throw CLI::ValidationError("--exponent", name + " doesn't use this");
    }
    if (metric.seed && !uses_seed) {
      throw CLI::ValidationError("--seed", name + " doesn't use this");
    }
  });
  return option;
}

// Differs each time the program is run
inline uint64_t random_seed() {
  std::random_device device;
  return static_cast<uint64_t>(device()) << 32 | device();
}

template <class T>
std::vector<float> flow_proportions(const FlowMetric& metric, const richdem::Array2D<T>& dem) {
  const auto nd       = no_data(dem);
  const auto exponent = metric.exponent.value_or(0);
  // Only called by the metrics which are random
  const auto seed = [&]() { return metric.seed ? *metric.seed : random_seed(); };

  std::vector<float> props(9 * static_cast<size_t>(dem.size()));

  if (metric.method == "D8") {
    richdem::flow_proportions_d8<T>(view(dem), props.data(), nd);
  } else if (metric.method == "D4") {
    richdem::flow_proportions_d4<T>(view(dem), props.data(), nd);
  } else if (metric.method == "Rho8") {
    richdem::flow_proportions_rho8<T>(view(dem), props.data(), nd, seed());
  } else if (metric.method == "Rho4") {
    richdem::flow_proportions_rho4<T>(view(dem), props.data(), nd, seed());
  } else if (metric.method == "Dinf") {
    richdem::flow_proportions_dinf<T>(view(dem), props.data(), nd);
  } else if (metric.method == "Quinn") {
    richdem::flow_proportions_quinn<T>(view(dem), props.data(), nd);
  } else if (metric.method == "Holmgren") {
    richdem::flow_proportions_holmgren<T>(view(dem), props.data(), exponent, nd);
  } else if (metric.method == "Freeman") {
    richdem::flow_proportions_freeman<T>(view(dem), props.data(), exponent, nd);
  } else {
    throw std::invalid_argument("Unrecognised method!");
  }
  return props;
}
