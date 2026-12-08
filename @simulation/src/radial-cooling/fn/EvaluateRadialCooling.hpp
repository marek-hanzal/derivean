#pragma once

#include "radial-cooling/schema/RadialCoolingState.hpp"
#include "thermal-sphere/schema/ThermalSphereProperties.hpp"

#include <cstdint>
#include <optional>

namespace derivean::simulation::radialCooling {

// Positive material properties and radius, nonnegative age and observation depth, and at least one sample per doubling.
[[nodiscard]] std::optional<RadialCoolingState> evaluateRadialCooling(
    const thermalSphere::ThermalSphereProperties& sphere,
    double elapsedSeconds,
    double observationDepthMeters,
    std::uint32_t samplesPerDoubling = 16U
);

} // namespace derivean::simulation::radialCooling
