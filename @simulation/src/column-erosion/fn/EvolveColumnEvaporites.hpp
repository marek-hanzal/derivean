#pragma once

#include "column-erosion/constant/ColumnErosionConstants.hpp"
#include "column-erosion/constant/RockCycleLithologyConstants.hpp"
#include "column-hydrosphere/constant/ColumnHydrosphereConstants.hpp"
#include "column-stratigraphy/constant/ColumnStratigraphyConstants.hpp"
#include "column-stratigraphy/fn/ColumnStratigraphyDeposition.hpp"
#include "column-stratigraphy/fn/ColumnStratigraphyExcavation.hpp"
#include "math/fn/Smoothstep.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/ColumnLithosphereGeometry.hpp"
#include "planet-columns/fn/CrustalLithologyTransferHelpers.hpp"
#include "planet-columns/fn/SyncPlanetColumnStratigraphy.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>

namespace derivean::simulation::columnErosion::detail {

// Evolves endorheic playa evaporite salt crust directly inside authoritative ColumnStratigraphy (Warren 2010):
// precipitates halite/gypsum from incoming catchment runoff solute flux (~150 mg/L) on arid dry closed sinks and
// dissolves exponentially (~1 Myr) when submerged by open water or flushed by humid climate (aridity < 0.8).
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
    const double clampedArea = std::max(cellAreaSquareMeters, 1.0);
    const double currentThickness =
        std::clamp(columns.evaporiteThicknessMeters[cellIndex], 0.0, planetColumns::maximumEvaporiteThicknessMeters);

    const auto dissolveEvaporiteToThickness = [&](double targetThicknessMeters) noexcept {
        const double clampedTarget = targetThicknessMeters > 1.0e-9 ? targetThicknessMeters : 0.0;
        const double removedThickness = std::max(0.0, currentThickness - clampedTarget);
        if (!(removedThickness > 0.0)) {
            return;
        }
        const double removedPerArea =
            removedThickness * columnStratigraphy::evaporiteGrainDensityKilogramsPerCubicMeter;
        const double liberatedFluidPerArea =
            columnStratigraphy::removeExplicitConstituentsTopDownFromColumnStratigraphy(
                columns.stratigraphy, cellIndex, 0.0, 0.0, 0.0, 0.0, 0.0, removedPerArea, 0.0, false);
        if (liberatedFluidPerArea > 0.0) {
            const double runoff = planetColumns::returnLiberatedPoreFluidToColumnOrAtmosphereRunoff(
                columns, cellIndex, liberatedFluidPerArea * clampedArea);
            if (runoff > 0.0) {
                columns.atmosphere.condensedSurfaceWaterMassKilograms += runoff;
            }
        }
        planetColumns::refreshColumnDerivedAggregatesFromStratigraphy(columns, cellIndex);
    };

    if (isSubmerged) {
        if (currentThickness > 0.0) {
            dissolveEvaporiteToThickness(
                currentThickness * std::exp(-std::min(durationSeconds / evaporiteDissolutionTimescaleSeconds, 80.0)));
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
        const double netEvaporativeDeficitMetersPerSecond =
            std::max(0.0, potentialEvaporationMetersPerSecond - grossPrecipitationMetersPerSecond);
        const double evaporativeFluxCapacity = clampedArea * netEvaporativeDeficitMetersPerSecond;
        const double evaporatedRunoffFlux = std::min(catchmentDischargeCubicMetersPerSecond, evaporativeFluxCapacity);
        const double soluteMassKilograms =
            evaporatedRunoffFlux * evaporiteRunoffSoluteConcentrationKilogramsPerCubicMeter * durationSeconds;
        const double maximumAddedThickness =
            std::max(0.0, planetColumns::maximumEvaporiteThicknessMeters - currentThickness);
        const double addedThicknessMeters = std::min(
            maximumAddedThickness,
            soluteMassKilograms / (clampedArea * columnStratigraphy::evaporiteGrainDensityKilogramsPerCubicMeter));
        if (addedThicknessMeters > 0.0) {
            columnStratigraphy::StratigraphicDepositionRequest request{};
            request.evaporiteMassPerAreaKilogramsPerSquareMeter =
                addedThicknessMeters * columnStratigraphy::evaporiteGrainDensityKilogramsPerCubicMeter;
            request.initialPorosityFraction = columnStratigraphy::evaporiteInitialPorosityFraction;
            request.initialCementationFraction = 0.5F;
            columnStratigraphy::depositOntoColumnStratigraphy(columns.stratigraphy, cellIndex, request);
            planetColumns::refreshColumnDerivedAggregatesFromStratigraphy(columns, cellIndex);
        }
        return;
    }

    if (currentThickness > 0.0 && aridityIndex < evaporiteHumidDissolutionUpperAridityIndex && unfrozenFactor > 0.0) {
        const double humidDissolutionWeight =
            (1.0 - math::evaluateSmoothStep(evaporiteHumidDissolutionLowerAridityIndex,
                                            evaporiteHumidDissolutionUpperAridityIndex, aridityIndex)) *
            unfrozenFactor;
        dissolveEvaporiteToThickness(currentThickness * std::exp(-std::min((humidDissolutionWeight * durationSeconds) /
                                                                               evaporiteDissolutionTimescaleSeconds,
                                                                           80.0)));
    }
}

} // namespace derivean::simulation::columnErosion::detail
