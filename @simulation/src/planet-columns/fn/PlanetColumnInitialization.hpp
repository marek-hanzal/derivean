#pragma once

#include "planet-columns/schema/PlanetColumns.hpp"
#include "planet-columns/schema/PlanetParameters.hpp"

#include <expected>
#include <stop_token>
#include <string>

namespace derivean::simulation::planetColumns {

struct AllocatedPlanetColumns {
    PlanetColumns columns{};
    double totalMantleMassKilograms = 0.0;
    double totalBasaltMassKilograms = 0.0;
    double totalSurfaceAreaSquareMeters = 0.0;
    double meanSurfaceTemperatureKelvin = 0.0;
    double meanMantleTemperatureKelvin = 0.0;
    double meanSurfaceLiquidFraction = 0.0;
};

[[nodiscard]] std::expected<void, std::string> validatePlanetParameters(const PlanetParameters& parameters);

// Validates parameters, builds the shared neutral VoronoiSphereGrid, and allocates core, mantle, and primordial
// basalt columns for the supplied total planetary volatile mass budget.
[[nodiscard]] std::expected<AllocatedPlanetColumns, std::string> allocateInitialPlanetColumns(
    const PlanetParameters& parameters, double totalVolatileMassKilograms, std::stop_token cancellation = {});

} // namespace derivean::simulation::planetColumns
