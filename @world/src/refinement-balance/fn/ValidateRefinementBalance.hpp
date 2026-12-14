#pragma once
#include "matter-field/schema/ExactMaterialFieldGeometry.hpp"
#include "refinement-balance/schema/RefinementBalanceInput.hpp"
#include <expected>
#include <string>

namespace derivean::world {
[[nodiscard]] std::expected<void, std::string> validateRefinementBalance(
    const RefinementBalanceInput& child, const ExactMaterialFieldVector& angularMomentumOrigin,
    const ExactMaterialFieldVector& ancestorCentroid, const ExactMaterialFieldNumber& relativeTolerance);
} // namespace derivean::world
