#pragma once
#include "hydrostatic-balance/schema/HydrostaticBalance.hpp"
#include "hydrostatic/schema/RadialInput.hpp"
#include "initial-equilibrium/schema/Solution.hpp"
#include "planet-motion/fn/EvaluateMotionGravity.hpp"
#include "planet-motion/schema/MotionMaterial.hpp"
#include <expected>
#include <stop_token>
#include <string>

namespace derivean::simulation::initialPlanet {
// Recover from S01 alone, then verify the private projection and its motion on the occupied geometry.
[[nodiscard]] std::expected<hydrostatic::HydrostaticBalance, std::string> verifyEquilibrium(
    const std::shared_ptr<const world::MaterialFields>& fields, const hydrostatic::RadialInput& input,
    const initialEquilibrium::Solution& equilibrium, const motion::MotionMaterial& material,
    double maximumRelativeForceResidual, std::stop_token cancellation, const motion::GravityBatch& runBatch = {});
} // namespace derivean::simulation::initialPlanet
