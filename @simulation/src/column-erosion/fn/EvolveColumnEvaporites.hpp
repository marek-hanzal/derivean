#pragma once

#include "column-erosion/constant/ColumnErosionConstants.hpp"
#include "column-erosion/constant/RockCycleLithologyConstants.hpp"
#include "column-hydrosphere/constant/ColumnHydrosphereConstants.hpp"
#include "math/fn/Smoothstep.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/ColumnLithosphereGeometry.hpp"
#include "planet-columns/fn/CrustalLithologyTransferHelpers.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>

namespace derivean::simulation::columnErosion::detail {

// Evolves endorheic playa evaporite salt crust thickness on one column (Warren 2010): precipitates halite/gypsum from
// incoming catchment runoff solute flux (~150 mg/L) on arid dry closed sinks (E_pot > P_gross) and dissolves
// exponentially (~1 Myr) when submerged by open water or flushed by humid climate (aridity < 0.8).
inline void evolveColumnEvaporiteForFluvialCell(planetColumns::PlanetColumns& columns, std::uint32_t cellIndex,
                                                bool isSubmerged, bool isEndorheicSink, bool isSubBoiling,
                                                double cellAreaSquareMeters,
                                                double catchmentDischargeCubicMetersPerSecond,
                                                double grossPrecipitationMetersPerSecond,
                                                double potentialEvaporationMetersPerSecond,
                                                double durationSeconds) noexcept {
    if (!(durationSeconds > 0.0)) {
        return;
    }
    double currentThickness =
        std::clamp(columns.evaporiteThicknessMeters[cellIndex], 0.0, planetColumns::maximumEvaporiteThicknessMeters);

    if (isSubmerged) {
        if (currentThickness > 0.0) {
            const double dissolved =
                currentThickness * std::exp(-std::min(durationSeconds / evaporiteDissolutionTimescaleSeconds, 80.0));
            columns.evaporiteThicknessMeters[cellIndex] = dissolved > 1.0e-9 ? dissolved : 0.0;
        }
        return;
    }

    const double surfaceTemperature = columns.surfaceTemperatureKelvin[cellIndex];
    const double surfaceAccessibleLiquidFraction = planetColumns::computeSurfaceAccessibleCrustMeltFraction(
        surfaceTemperature, columns.surfaceLiquidFraction[cellIndex], columns.lithosphereThicknessMeters[cellIndex]);
    if (!isSubBoiling || surfaceAccessibleLiquidFraction > magmaticLithologyResetLiquidFractionLowerThreshold) {
        return;
    }

    const double unfrozenFactor = math::evaluateSmoothStep(
        fluvialFrozenRunoffLowerTemperatureKelvin, fluvialFrozenRunoffUpperTemperatureKelvin, surfaceTemperature);
    const double aridityIndex =
        std::clamp(std::max(0.0, potentialEvaporationMetersPerSecond) /
                       std::max(grossPrecipitationMetersPerSecond,
                                columnHydrosphere::budykoAridityDenominatorFloorMetersPerSecond),
                   0.0, columnHydrosphere::maximumBudykoAridityIndex);

    if (isEndorheicSink && potentialEvaporationMetersPerSecond > grossPrecipitationMetersPerSecond &&
        surfaceTemperature > evaporiteBrineFreezingTemperatureKelvin && catchmentDischargeCubicMetersPerSecond > 0.0) {
        const double clampedArea = std::max(cellAreaSquareMeters, 1.0);
        const double netEvaporativeDeficitMetersPerSecond =
            std::max(0.0, potentialEvaporationMetersPerSecond - grossPrecipitationMetersPerSecond);
        const double evaporativeFluxCapacity = clampedArea * netEvaporativeDeficitMetersPerSecond;
        const double evaporatedRunoffFlux = std::min(catchmentDischargeCubicMetersPerSecond, evaporativeFluxCapacity);
        const double soluteMassKilograms =
            evaporatedRunoffFlux * evaporiteRunoffSoluteConcentrationKilogramsPerCubicMeter * durationSeconds;
        const double addedThicknessMeters =
            soluteMassKilograms / (clampedArea * planetColumns::evaporiteSaltDensityKilogramsPerCubicMeter);
        columns.evaporiteThicknessMeters[cellIndex] =
            std::min(planetColumns::maximumEvaporiteThicknessMeters, currentThickness + addedThicknessMeters);
        return;
    }

    if (currentThickness > 0.0 && aridityIndex < evaporiteHumidDissolutionUpperAridityIndex && unfrozenFactor > 0.0) {
        const double humidDissolutionWeight =
            (1.0 - math::evaluateSmoothStep(evaporiteHumidDissolutionLowerAridityIndex,
                                            evaporiteHumidDissolutionUpperAridityIndex, aridityIndex)) *
            unfrozenFactor;
        const double dissolved =
            currentThickness *
            std::exp(
                -std::min((humidDissolutionWeight * durationSeconds) / evaporiteDissolutionTimescaleSeconds, 80.0));
        columns.evaporiteThicknessMeters[cellIndex] = dissolved > 1.0e-9 ? dissolved : 0.0;
    }
}

} // namespace derivean::simulation::columnErosion::detail
