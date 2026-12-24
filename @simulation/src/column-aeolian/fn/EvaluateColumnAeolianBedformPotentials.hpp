#pragma once

#include "column-hydrosphere/schema/ColumnHydrologicDrainageSnapshot.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"

#include <cstdint>

namespace derivean::simulation::columnAeolian::detail {

// Evaluates local subaerial shoreline freeboard exposure (0 under water, C^1 Hermite taper across coastal freeboard)
// and continuous erg sand-accumulation vs scoured deflation-lag bedform potentials [0, 1].
[[nodiscard]] double computeLocalShorelineFreeboardExposure(const world::voronoiSphere::VoronoiSphereGrid& grid,
                                                            const planetColumns::PlanetColumns& columns,
                                                            std::uint32_t cellIndex) noexcept;

void evaluateColumnAeolianBedformPotentials(
    const world::voronoiSphere::VoronoiSphereGrid& grid, const planetColumns::PlanetColumns& columns,
    const columnHydrosphere::ColumnHydrologicDrainageSnapshot& drainageSnapshot, std::uint32_t columnIndex,
    double exposedSurfaceFactor, double localFrictionVelocityMetersPerSecond, double wetImpactThresholdMetersPerSecond,
    double localSaltationMassFluxKilogramsPerMeterSecond, double referenceFluxScaleKilogramsPerMeterSecond,
    bool hasImpactFluence, bool hasPrecipitationField, double localPrecipitationMetersPerSecond,
    double localAridityIndex, float& sandAccumulationPotentialOut, float& deflationLagPotentialOut) noexcept;

} // namespace derivean::simulation::columnAeolian::detail
