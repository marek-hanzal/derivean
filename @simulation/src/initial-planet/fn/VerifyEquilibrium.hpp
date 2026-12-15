#pragma once
#include "hydrostatic-balance/schema/HydrostaticBalance.hpp"
#include "hydrostatic/schema/RadialInput.hpp"
#include "initial-equilibrium/schema/Solution.hpp"
#include "thermodynamics/schema/ThermodynamicState.hpp"
#include <expected>
#include <span>
#include <stop_token>
#include <string>

namespace derivean::simulation::initialPlanet {
// Recover from S01 alone, then verify the private projection and hydrostatic balance on the occupied geometry.
[[nodiscard]] std::expected<hydrostatic::HydrostaticBalance, std::string> verifyEquilibrium(
    const std::shared_ptr<const world::MaterialFields>& fields, const hydrostatic::RadialInput& input,
    const initialEquilibrium::Solution& equilibrium, std::span<const thermodynamics::ThermodynamicState> materialStates,
    double maximumRelativeForceResidual, std::stop_token cancellation = {});
} // namespace derivean::simulation::initialPlanet
