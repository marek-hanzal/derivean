#pragma once

#include "cooling-settling-sphere/schema/CoupledSphereState.hpp"
#include "gravity/constant/NewtonianGravitationalConstant.hpp"

#include <cmath>
#include <optional>

namespace derivean::application::ui {

[[nodiscard]] inline std::optional<double> computeCoolingSettlingSurfaceGravityMetersPerSecondSquared(
    const simulation::coolingSettlingSphere::CoupledSphereState& snapshot) noexcept {
    if (snapshot.shells.empty()) {
        return std::nullopt;
    }
    const double radiusMeters = snapshot.shells.back().innerDepthMeters;
    const double massKilograms = snapshot.dispersedMassKilograms + snapshot.carrierMassKilograms;
    const double gravity = simulation::gravity::newtonianGravitationalConstantCubicMetersPerKilogramSecondSquared *
        massKilograms / (radiusMeters * radiusMeters);
    if (radiusMeters <= 0.0 || !std::isfinite(gravity) || gravity <= 0.0) {
        return std::nullopt;
    }
    return gravity;
}

} // namespace derivean::application::ui
