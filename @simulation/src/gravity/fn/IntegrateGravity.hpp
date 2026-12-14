#pragma once
#include "gravity/schema/GravityMechanics.hpp"
#include "gravity/schema/GravityMechanicsError.hpp"
#include <expected>
#include <stop_token>
#include <string>

namespace derivean::simulation::gravity {
// Internal volume integration. Retain the given field and reject unresolved interactions as a whole.
[[nodiscard]] std::expected<GravityMechanics, std::string> integrateGravity(const GravityView& field);
[[nodiscard]] std::expected<GravityMechanics, GravityMechanicsError> integrateGravityWithDiagnostics(
    const GravityView& field, std::stop_token cancellation = {});
} // namespace derivean::simulation::gravity
