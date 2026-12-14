#pragma once
#include "hydrostatic-balance/schema/CornerResidual.hpp"
#include "hydrostatic-balance/schema/OccupiedShell.hpp"
#include "planet-motion/fn/MotionVelocities.hpp"
#include <expected>
#include <span>
#include <string>

namespace derivean::simulation::initialPlanet {
// Both accelerations come from S10 on the same initial geometry with the same consistent mass.
[[nodiscard]] std::expected<hydrostatic::CornerResidual, std::string> verifyCorners(
    std::span<const motion::CornerVectors> accelerationMetersPerSecondSquared,
    std::span<const motion::CornerVectors> gravityMetersPerSecondSquared,
    std::span<const hydrostatic::balance::OccupiedShell> shells, double maximumRelativeForceResidual);
} // namespace derivean::simulation::initialPlanet
