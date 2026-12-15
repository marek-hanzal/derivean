#pragma once

#include "interval/schema/IntervalPosition.hpp"

#include <optional>
#include <string>

namespace derivean::simulation::graph {

enum class CalculationAction { accept, split, repeat, sleep, reject };

struct CalculationDecision {
    CalculationAction action = CalculationAction::accept;
    // Interior cut for split, next necessary evaluation for sleep. A wake can end sleep earlier.
    std::optional<interval::IntervalPosition> position{};
    std::string reason{};
};

} // namespace derivean::simulation::graph
