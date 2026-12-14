#pragma once
#include "gravity-interaction/schema/GravityBody.hpp"
#include "gravity-interaction/schema/GravityInteraction.hpp"
#include <expected>
#include <optional>
#include <string>

namespace derivean::simulation::gravity {
// Distinct centred bodies. An empty optional leaves the pair to the general integration rule.
[[nodiscard]] std::expected<std::optional<GravityInteraction>, std::string> slenderInteraction(
    const GravityBody& first, const GravityBody& second);
} // namespace derivean::simulation::gravity
