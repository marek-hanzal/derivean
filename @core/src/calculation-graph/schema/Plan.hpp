#pragma once

#include "calculation-graph/schema/PlannedField.hpp"
#include "calculation-graph/schema/PlannedInput.hpp"
#include "calculation-graph/schema/PlannedIteration.hpp"
#include "calculation-graph/schema/PlannedNode.hpp"
#include "calculation-graph/schema/PlannedWake.hpp"

#include <array>

namespace derivean::core::graph {

template <typename Quantity, std::size_t nodeCount, std::size_t fieldCount, std::size_t inputCount,
          std::size_t iterationCount, std::size_t wakeCount>
struct Plan {
    using QuantityType = Quantity;
    std::array<PlannedNode, nodeCount> nodes{};
    std::array<PlannedField<Quantity>, fieldCount> fields{};
    std::array<PlannedInput, inputCount> inputs{};
    std::array<PlannedIteration, iterationCount> iterations{};
    std::array<PlannedWake, wakeCount> wakes{};
    bool operator==(const Plan&) const = default;
};

} // namespace derivean::core::graph
