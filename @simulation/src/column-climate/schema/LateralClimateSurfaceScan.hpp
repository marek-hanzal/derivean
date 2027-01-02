#pragma once

#include <vector>

namespace derivean::simulation::columnClimate {

// Surface water depth, air-surface boundary elevation, sea-level datum, and liquid-water fraction scanned once per
// thermal substep and shared between terrestrial snow cover and coupled 2D lateral heat transport.
struct LateralClimateSurfaceScan {
    std::vector<double> waterDepthMeters;
    std::vector<double> surfaceBoundaryHeightMeters;
    double seaLevelReferenceMeters = 0.0;
    double surfaceLiquidWaterAreaFraction = 0.0;
    double meanLiquidWaterTemperatureKelvin = 288.0;
    double meanCommittedPrecipitableWaterKilogramsPerSquareMeter = 0.0;
    double boilingThresholdKelvin = 0.0;
    bool hasCondensedSurfaceWater = false;
    bool hasMeanCommittedPrecipitableWater = false;
};

} // namespace derivean::simulation::columnClimate
