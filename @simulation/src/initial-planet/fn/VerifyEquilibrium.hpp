#pragma once
#include "hydrostatic-balance/schema/HydrostaticBalance.hpp"
#include "hydrostatic/schema/RadialInput.hpp"
#include "initial-equilibrium/schema/Solution.hpp"
#include "planet-motion/schema/MotionMaterial.hpp"
#include <expected>
#include <stop_token>
#include <string>

namespace derivean::simulation::initialPlanet {
// The projection has moved its points into S01. Recover material from those fields before this check.
[[nodiscard]] std::expected<hydrostatic::HydrostaticBalance, std::string> verifyEquilibrium(
    const std::shared_ptr<const world::MaterialFields>& fields, const hydrostatic::RadialInput& input,
    const initialEquilibrium::Solution& equilibrium, const motion::MotionMaterial& material,
    double maximumRelativeForceResidual, std::stop_token cancellation);
} // namespace derivean::simulation::initialPlanet
