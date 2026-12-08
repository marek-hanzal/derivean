#pragma once

#include "hydrostatic-head/fn/ComputeHydrostaticHeadPressure.hpp"
#include "submerged-buoyancy/schema/SubmergedBuoyancyReadings.hpp"

#include <cmath>
#include <optional>

namespace derivean::simulation::submergedBuoyancy {

// A fully submerged prism in a hydrostatic fluid. Density difference is parcel minus fluid.
[[nodiscard]] inline std::optional<SubmergedBuoyancyReadings> computeSubmergedBuoyancy(
    double fluidDensityKilogramsPerCubicMeter, double parcelDensityDifferenceKilogramsPerCubicMeter,
    double horizontalAreaSquareMeters, double heightMeters, double gravityMetersPerSecondSquared
) noexcept {
    const auto pressureDifference = hydrostaticHead::computeHydrostaticHeadPressurePascals(
        fluidDensityKilogramsPerCubicMeter, gravityMetersPerSecondSquared, heightMeters);
    const double volume = horizontalAreaSquareMeters * heightMeters;
    const double parcelDensity = fluidDensityKilogramsPerCubicMeter + parcelDensityDifferenceKilogramsPerCubicMeter;
    if (!pressureDifference || !std::isfinite(volume) || volume <= 0.0 ||
        !std::isfinite(horizontalAreaSquareMeters) || horizontalAreaSquareMeters <= 0.0 ||
        !std::isfinite(parcelDensity) || parcelDensity <= 0.0) {
        return std::nullopt;
    }
    const double displacedMass = fluidDensityKilogramsPerCubicMeter * volume;
    const double parcelMass = parcelDensity * volume;
    const double pressureForce = *pressureDifference * horizontalAreaSquareMeters;
    const double weight = parcelMass * gravityMetersPerSecondSquared;
    // Keep the density difference explicit so a small buoyancy survives near neutral balance.
    const double netForce = -parcelDensityDifferenceKilogramsPerCubicMeter * volume * gravityMetersPerSecondSquared;
    if (!std::isfinite(displacedMass) || !std::isfinite(parcelMass) ||
        !std::isfinite(pressureForce) || !std::isfinite(weight) || !std::isfinite(netForce)) {
        return std::nullopt;
    }
    return SubmergedBuoyancyReadings{*pressureDifference, pressureForce, weight, netForce};
}

} // namespace derivean::simulation::submergedBuoyancy
