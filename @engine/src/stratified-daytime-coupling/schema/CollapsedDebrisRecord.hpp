#pragma once

#include "stratified-continuum/constant/StratifiedContinuumConstants.hpp"

#include <array>
#include <cstdint>

namespace derivean::engine::stratifiedDaytimeCoupling {

// Deterministic kinematic and conserved-mass record of a collapsed overhang or arch span fragment,
// usable directly by callers to spawn ballistic-voxels debris or audit mass handoff.
struct CollapsedDebrisRecord {
    std::uint32_t sourceColumnEastIndex = 0U;
    std::uint32_t sourceColumnNorthIndex = 0U;
    double sourceBottomElevationMeters = 0.0;
    double sourceTopElevationMeters = 0.0;
    std::uint32_t materialPropertyRowIndex = 0U;
    std::uint32_t carrierFluidPropertyRowIndex = 0U;
    double effectiveSolidGrainDensityKilogramsPerCubicMeter = 2'650.0;
    double temperatureKelvin = 288.15;
    double solidMassKilograms = 0.0;
    double carrierFluidMassKilograms = 0.0;
    std::array<double, stratifiedContinuum::maximumReactiveSoluteSpeciesCount> dissolvedSoluteMassKilograms{};
    double launchVelocityEastMetersPerSecond = 0.0;
    double launchVelocityNorthMetersPerSecond = 0.0;
    double launchVelocityUpMetersPerSecond = 0.0;
    bool exportedFromStratifiedVolume = false;
};

} // namespace derivean::engine::stratifiedDaytimeCoupling
