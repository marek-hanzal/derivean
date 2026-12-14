#pragma once
#include "hydrostatic-balance/schema/BalanceDiagnostics.hpp"
#include <optional>
#include <string>

namespace derivean::simulation::hydrostatic {
struct BalanceError {
    std::string reason;
    std::optional<std::size_t> point{};
    std::optional<BalanceDiagnostics> diagnostics{};
    std::optional<std::size_t> otherPoint{};
};
} // namespace derivean::simulation::hydrostatic
