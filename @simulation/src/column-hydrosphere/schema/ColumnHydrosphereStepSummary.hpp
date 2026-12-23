#pragma once

#include <cstdint>

namespace derivean::simulation::columnHydrosphere {

// Step-level planetary hydrosphere diagnostics emitted by evolveColumnHydrosphere for inspection and verification.
struct ColumnHydrosphereStepSummary {
    std::uint32_t activeWetBasinCount = 0U;
    std::uint32_t wetColumnCount = 0U;
    std::uint32_t drySubZeroColumnCount = 0U;
    double wetSurfaceAreaFraction = 0.0;
    double totalSurfaceWaterMassKilograms = 0.0;
    double evaporatedWaterMassKilograms = 0.0;
    double precipitatedWaterMassKilograms = 0.0;
    double boiledWaterMassKilograms = 0.0;
    double maximumWaterDepthMeters = 0.0;
    double minimumBasinSurfaceElevationMeters = 0.0;
    double maximumBasinSurfaceElevationMeters = 0.0;
};

} // namespace derivean::simulation::columnHydrosphere
