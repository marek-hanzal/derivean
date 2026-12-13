#pragma once
#include "calculation-graph/schema/PlannedField.hpp"
#include "calculation-graph/schema/PlannedInput.hpp"
#include "calculation-graph/schema/PlannedIteration.hpp"
#include "calculation-graph/schema/PlannedNode.hpp"
#include "calculation-graph/schema/PlannedWake.hpp"
#include <array>

namespace derivean::simulation::graph {
template <std::size_t nodeCount, std::size_t fieldCount, std::size_t inputCount, std::size_t iterationCount,
          std::size_t wakeCount>
struct Plan {
    std::array<PlannedNode, nodeCount> nodes{};
    std::array<PlannedField, fieldCount> fields{};
    std::array<PlannedInput, inputCount> inputs{};
    std::array<PlannedIteration, iterationCount> iterations{};
    std::array<PlannedWake, wakeCount> wakes{};
    bool operator==(const Plan&) const = default;
};
} // namespace derivean::simulation::graph
