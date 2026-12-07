//
// Space breakdown of an index, reported as Google Benchmark counters.
//

#pragma once

#include <cstdlib>
#include <iostream>
#include <memory>
#include <sstream>
#include <string>

#include <benchmark/benchmark.h>
#include <nlohmann/json.hpp>
#include <sdsl/io.hpp>
#include <sdsl/structure_tree.hpp>

namespace inner_space {

// Size of a node of the structure tree; a node with no size of its own (e.g., the index root) gets the
// sum of its children.
inline std::size_t NodeSize(const nlohmann::json& t_node) {
  const auto& size = t_node.at("size");
  std::size_t bytes = size.is_string() ? std::stoull(size.get<std::string>()) : size.get<std::size_t>();
  if (bytes == 0) {
    for (const auto& child : t_node.value("children", nlohmann::json::array())) {
      bytes += NodeSize(child);
    }
  }
  return bytes;
}

// Adds a counter per leaf component (a node whose children do not repeat its own name). Nested index
// nodes created by the base classes repeat the name of the index, so they are traversed, not reported.
inline void AddComponents(benchmark::State& t_state, const nlohmann::json& t_node, const std::string& t_index_name) {
  for (const auto& child : t_node.value("children", nlohmann::json::array())) {
    const auto name = child.value("name", std::string{});
    if (name == t_index_name) {
      AddComponents(t_state, child, t_index_name);
    } else {
      t_state.counters["Size_" + name + "(bytes)"] += static_cast<double>(NodeSize(child));
    }
  }
}

}  // namespace inner_space

// Reports the total size of t_index, its bits per symbol over a text of length t_n, and the size of each
// component named in its serialization ("Size_<component>(bytes)"), as written by sdsl::write_structure.
template <typename TIndex>
void ReportSpace(benchmark::State& t_state, const TIndex& t_index, std::size_t t_n) {
  for (auto _ : t_state) {}

  const std::string kIndexName = "index";
  std::unique_ptr<sdsl::structure_tree_node> root(new sdsl::structure_tree_node("root", "root"));
  sdsl::nullstream ns;
  sdsl::serialize(t_index, ns, root.get(), kIndexName);
  std::stringstream ss;
  sdsl::write_structure_tree<sdsl::JSON_FORMAT>(root->children.begin()->second.get(), ss, 0);
  if (std::getenv("SRI_PRINT_STRUCTURE")) {
    std::cerr << ss.str() << std::endl;
  }
  auto tree = nlohmann::json::parse(ss.str());

  const auto total = inner_space::NodeSize(tree);
  t_state.counters["n"] = static_cast<double>(t_n);
  t_state.counters["Size(bytes)"] = static_cast<double>(total);
  t_state.counters["Bits_x_Symbol"] = static_cast<double>(total) * 8 / static_cast<double>(t_n);
  inner_space::AddComponents(t_state, tree, kIndexName);
}
