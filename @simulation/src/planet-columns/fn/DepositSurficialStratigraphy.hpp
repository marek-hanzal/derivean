#pragma once

#include "column-stratigraphy/fn/ColumnStratigraphyAccess.hpp"
#include "column-stratigraphy/fn/ColumnStratigraphyDeposition.hpp"
#include "column-stratigraphy/fn/HorizonPhysicalProperties.hpp"
#include "planet-columns/fn/SurfaceSoluteExchangeHelpers.hpp"
#include "planet-columns/fn/SyncPlanetColumnStratigraphy.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>

namespace derivean::simulation::planetColumns {

// Deposits freshly transported surficial silicate, clastic, and carbonate loads onto a column's exposed stratigraphic
// horizon, optionally saturating fresh subaqueous pore space conservatively from unfrozen surface water and ambient
// dissolved surface solute reservoirs, returning the signed surface-reservoir exchange (negative = withdrawn solute).
[[nodiscard]] inline SurfaceFluidAndSoluteExchange depositSurficialClasticsAndCarbonateIntoColumn(
    PlanetColumns& columns, std::size_t cellIndex, double cellAreaSquareMeters, double inverseAreaPerSquareMeter,
    double addedBasaltPerArea, double addedFelsicPerArea, double addedCoarsePerArea, double addedFinePerArea,
    double addedCarbonatePerArea, float initialPorosityFraction, bool saturateSubaqueousPores,
    const AmbientSurfaceSoluteRatios& ambientSoluteRatios = {}) noexcept {
    SurfaceFluidAndSoluteExchange exchange{};
    const double addedSilicatePerArea = addedBasaltPerArea + addedFelsicPerArea;
    const double clasticSum = addedCoarsePerArea + addedFinePerArea;
    const double depositCoarsePerArea = (clasticSum > addedSilicatePerArea && clasticSum > 0.0)
                                            ? (addedCoarsePerArea * (addedSilicatePerArea / clasticSum))
                                            : addedCoarsePerArea;
    const double depositFinePerArea = (clasticSum > addedSilicatePerArea)
                                          ? std::max(0.0, addedSilicatePerArea - depositCoarsePerArea)
                                          : addedFinePerArea;
    const double excessCoarsePerArea = std::max(0.0, addedCoarsePerArea - depositCoarsePerArea);
    const double excessFinePerArea = std::max(0.0, addedFinePerArea - depositFinePerArea);

    if (addedSilicatePerArea > 0.0 || addedCarbonatePerArea > 0.0) {
        const double unfrozenWaterMass =
            saturateSubaqueousPores
                ? std::max(0.0, columns.waterMassKilograms[cellIndex] - columns.surfaceIceMassKilograms[cellIndex])
                : 0.0;
        const double unfrozenWaterPerArea = unfrozenWaterMass * inverseAreaPerSquareMeter;
        columnStratigraphy::StratigraphicDepositionRequest request{};
        request.maficSilicateMassPerAreaKilogramsPerSquareMeter = addedBasaltPerArea;
        request.felsicSilicateMassPerAreaKilogramsPerSquareMeter = addedFelsicPerArea;
        request.coarseClasticMassPerAreaKilogramsPerSquareMeter = depositCoarsePerArea;
        request.fineClasticMassPerAreaKilogramsPerSquareMeter = depositFinePerArea;
        request.carbonateCarbonDioxideMassPerAreaKilogramsPerSquareMeter = addedCarbonatePerArea;
        request.initialPorosityFraction = initialPorosityFraction;
        request.initialCementationFraction = 0.0F;
        request.subaqueousDeposition = saturateSubaqueousPores && (unfrozenWaterMass > 0.0);
        request.availableUnfrozenSurfaceWaterPerAreaKilogramsPerSquareMeter = unfrozenWaterPerArea;
        request.availableSurfaceCarbonateSolutePerAreaKilogramsPerSquareMeter =
            unfrozenWaterPerArea * ambientSoluteRatios.carbonateSolutePerWaterMass;
        request.availableSurfaceSilicaAndIronSolutePerAreaKilogramsPerSquareMeter =
            unfrozenWaterPerArea * ambientSoluteRatios.silicaSolutePerWaterMass;
        request.availableSurfaceHaliteSaltsSolutePerAreaKilogramsPerSquareMeter =
            unfrozenWaterPerArea * ambientSoluteRatios.haliteSaltPerWaterMass;
        const auto deposition =
            columnStratigraphy::depositOntoColumnStratigraphy(columns.stratigraphy, cellIndex, request);
        if (deposition.withdrawnSurfaceWaterPerAreaKilogramsPerSquareMeter > 0.0) {
            withdrawUnfrozenSurfaceWaterForPoreSaturation(
                columns, cellIndex,
                deposition.withdrawnSurfaceWaterPerAreaKilogramsPerSquareMeter * cellAreaSquareMeters);
        }
        exchange.dissolvedCarbonateSoluteMassKilograms =
            -deposition.withdrawnSurfaceCarbonateSolutePerAreaKilogramsPerSquareMeter * cellAreaSquareMeters;
        exchange.dissolvedSilicaSoluteMassKilograms =
            -deposition.withdrawnSurfaceSilicaAndIronSolutePerAreaKilogramsPerSquareMeter * cellAreaSquareMeters;
        exchange.dissolvedHaliteSaltMassKilograms =
            -deposition.withdrawnSurfaceHaliteSaltsSolutePerAreaKilogramsPerSquareMeter * cellAreaSquareMeters;
    }
    if ((excessCoarsePerArea > 0.0 || excessFinePerArea > 0.0) &&
        columns.stratigraphy.activeUnitCount[cellIndex] > 0U) {
        const std::uint32_t topIndex = static_cast<std::uint32_t>(columns.stratigraphy.activeUnitCount[cellIndex] - 1U);
        auto topUnit = columnStratigraphy::readStratigraphicHorizonUnit(columns.stratigraphy, cellIndex, topIndex);
        topUnit.coarseClasticMassPerAreaKilogramsPerSquareMeter += excessCoarsePerArea;
        topUnit.fineClasticMassPerAreaKilogramsPerSquareMeter += excessFinePerArea;
        columnStratigraphy::clampStratigraphicHorizonUnitInPlace(topUnit);
        columnStratigraphy::writeStratigraphicHorizonUnit(columns.stratigraphy, cellIndex, topIndex, topUnit);
    }
    return exchange;
}

} // namespace derivean::simulation::planetColumns
