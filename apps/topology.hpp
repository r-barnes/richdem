#pragma once

#include <richdem/common/constants.hpp>
#include <richdem/ui/cli_options.hpp>

#include <map>
#include <string>

// Adds an option which sets `topology`, whose value is the default
inline void add_topology(CLI::App& app, richdem::Topology& topology) {
  const std::map<std::string, richdem::Topology> topologies = {
      {"D8", richdem::Topology::D8}, {"D4", richdem::Topology::D4}};
  app.add_option_function<std::string>(
         "-t,--topology",
         [&topology, topologies](const std::string& name) { topology = topologies.at(name); },
         "Whether water can move diagonally (D8, the default) or not (D4)")
      ->check(CLI::IsMember({"D8", "D4"}));
}
