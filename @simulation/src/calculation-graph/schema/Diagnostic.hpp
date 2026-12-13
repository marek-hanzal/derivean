#pragma once
#include <string_view>

namespace derivean::simulation::graph {
enum class Problem {
    none,
    emptyName,
    duplicateNode,
    ambiguousSource,
    missingInput,
    invalidSource,
    unauthorizedWrite,
    missingOutput,
    incompatibleUnit,
    incompatibleQuantity,
    incompatibleShape,
    incompatibleScope,
    incompatibleOrigin,
    duplicateInput,
    privateOutput,
    invalidPublication,
    missingInitial,
    invalidIteration,
    missingInterval,
    invalidWake,
    duplicateWake,
    missingStock,
    invalidStock,
    missingBalance,
    duplicateBalance,
    invalidContribution,
    cycle
};

struct Diagnostic {
    Problem reason = Problem::none;
    std::string_view node{};
    std::string_view field{};
    bool operator==(const Diagnostic&) const = default;

    constexpr explicit operator bool() const {
        return reason != Problem::none;
    }
};
} // namespace derivean::simulation::graph
