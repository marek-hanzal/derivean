#pragma once

#include "column-climate/schema/LateralClimateSurfaceScan.hpp"

#include <span>

namespace derivean::simulation::columnClimate {

// Substep radiative and surface-water inputs for coupled 2D ocean+atmosphere lateral heat transport equilibrium (SI).
struct LateralClimateHeatTransportInputs {
    double solarConstantWattsPerSquareMeter = 0.0;
    double baseGreenhouseBlanketingFactor = 1.0;
    double atmosphericInfraredOpticalDepth = 0.0;
    double atmosphericShortwaveAlbedo = 0.0;
    double meanBareBondAlbedo = 0.0;
    double globalEffectiveBondAlbedo = 0.0;
    double meanSurfaceTemperatureKelvin = 288.0;
    double totalSpatialSurfaceWaterMassKilograms = 0.0;
    std::span<const double> latitudeInsolationFactors{};
    std::span<const double> precomputedTerrestrialSnowCoverFraction{};
    const LateralClimateSurfaceScan* precomputedSurfaceScan = nullptr;
    double thermalSubstepDurationSeconds = 0.0;
    bool atmosphereActive = false;
};

} // namespace derivean::simulation::columnClimate
