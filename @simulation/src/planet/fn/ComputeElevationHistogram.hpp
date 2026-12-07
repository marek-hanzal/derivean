#pragma once

#include "planet/type/ElevationHistogram.hpp"
#include "planet/type/FieldDistributionSummary.hpp"
#include "planet/type/PlanetConfiguration.hpp"
#include "planet/type/PlanetState.hpp"
#include "sphere/type/VoronoiSphereGrid.hpp"

#include <span>

namespace derivean::simulation::planet {

FieldDistributionSummary computeAreaWeightedFieldSummary(
    std::span<const double> cellValues,
    std::span<const double> cellAreasSquareMeters
) noexcept;

ElevationHistogram computeAreaWeightedElevationHistogram(
    std::span<const double> cellElevationsMeters,
    std::span<const double> cellAreasSquareMeters
) noexcept;

ElevationHistogram computePlanetElevationHistogram(
    const sphere::VoronoiSphereGrid& grid,
    const PlanetConfiguration& configuration,
    const PlanetState& state
) noexcept;

} // namespace derivean::simulation::planet
