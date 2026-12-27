#pragma once

#include "column-aeolian/fn/EvaluateAeolianMoistureAndBedformLaws.hpp"
#include "column-aeolian/fn/EvaluateAeolianSubaerialExposure.hpp"
#include "column-biosphere/fn/EvaluateColumnVegetationTraits.hpp"
#include "column-hydrosphere/fn/SpatialSurfaceWaterBalance.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>

namespace derivean::simulation::columnImpacts {

// Resolves a hydrostatic sea-level fallback strictly when spatial waterMassKilograms is empty while condensed global
// surface water is present; returns -infinity whenever spatial water is authoritative or the planet is waterless.
[[nodiscard]] inline double resolveUnroutedAeolianSeaLevelElevationMeters(const planetColumns::PlanetColumns& columns,
                                                                          core::WorkQueue* workQueue = nullptr) {
    if (!columns.grid || columns.columnCount() == 0U) {
        return -std::numeric_limits<double>::infinity();
    }
    if (columnHydrosphere::sumSpatialSurfaceWaterMassKilograms(columns, workQueue) > 0.0) {
        return -std::numeric_limits<double>::infinity();
    }
    const double condensedSurfaceWater = columns.atmosphere.condensedSurfaceWaterMassKilograms;
    if (!std::isfinite(condensedSurfaceWater) || !(condensedSurfaceWater > 0.0)) {
        return -std::numeric_limits<double>::infinity();
    }
    return columnAeolian::computeHydrostaticSeaLevelElevationMeters(columns, workQueue);
}

// Local aeolian crater abrasion exposure factor in [0, 1] gating wind abrasion strictly to subaerial, ice-free,
// bare or sparsely vegetated columns:
//   - Returns exact 0.0 for any submerged column (waterMassKilograms > 0 or below unrouted sea level).
//   - Returns exact 0.0 for fully ice-covered columns and scales linearly with ice-free fraction (1 - iceCover).
//   - Applies Raupach (1993) / Okin (2008) cube-law vegetation shear-stress sheltering R^3 when biosphere is active.
[[nodiscard]] inline double computeColumnAeolianCraterExposureFactor(
    const planetColumns::PlanetColumns& columns, std::uint32_t cellIndex,
    double unroutedSeaLevelElevationMeters = -std::numeric_limits<double>::infinity()) noexcept {
    if (!columns.grid || cellIndex >= columns.columnCount()) {
        return 0.0;
    }
    if (cellIndex < columns.waterMassKilograms.size() && columns.waterMassKilograms[cellIndex] > 0.0) {
        return 0.0;
    }
    const double subaerialExposure = columnAeolian::computeSubaerialShorelineExposureFactor(
        columns.elevationMeters[cellIndex], unroutedSeaLevelElevationMeters);
    if (!(subaerialExposure > 0.0)) {
        return 0.0;
    }
    const double iceCoverFraction = cellIndex < columns.surfaceIceFraction.size()
                                        ? std::clamp(columns.surfaceIceFraction[cellIndex], 0.0, 1.0)
                                        : 0.0;
    const double iceFreeFraction = 1.0 - iceCoverFraction;
    if (!(iceFreeFraction > 0.0)) {
        return 0.0;
    }
    double vegetationExposure = 1.0;
    if (columns.parameters.enableBiosphere && cellIndex < columns.vegetationCarbonMassKilograms.size() &&
        columns.vegetationCarbonMassKilograms[cellIndex] > 0.0) {
        const double biomassDensityKilogramsPerSquareMeter =
            columnBiosphere::computeColumnVegetationCarbonDensityKilogramsPerSquareMeter(columns, cellIndex);
        if (biomassDensityKilogramsPerSquareMeter > 0.0) {
            const double leafAreaIndex =
                columnBiosphere::evaluateColumnVegetationTraits(biomassDensityKilogramsPerSquareMeter).leafAreaIndex;
            const double stressRatio = columnAeolian::evaluateAeolianVegetationStressRatio(leafAreaIndex);
            vegetationExposure = stressRatio * stressRatio * stressRatio;
        }
    }
    return subaerialExposure * iceFreeFraction * vegetationExposure;
}

} // namespace derivean::simulation::columnImpacts
