#pragma once

#include "column-stratigraphy/constant/ColumnStratigraphyConstants.hpp"
#include "column-stratigraphy/schema/ColumnStratigraphyState.hpp"
#include "column-stratigraphy/schema/StratigraphicHorizonUnit.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>

namespace derivean::simulation::columnStratigraphy {

inline void resizeStratigraphicHorizonLayer(StratigraphicHorizonLayer& layer, std::size_t columnCount) {
    layer.maficSilicateMassPerAreaKilogramsPerSquareMeter.assign(columnCount, 0.0);
    layer.felsicSilicateMassPerAreaKilogramsPerSquareMeter.assign(columnCount, 0.0);
    layer.coarseClasticMassPerAreaKilogramsPerSquareMeter.assign(columnCount, 0.0);
    layer.fineClasticMassPerAreaKilogramsPerSquareMeter.assign(columnCount, 0.0);
    layer.carbonateCarbonDioxideMassPerAreaKilogramsPerSquareMeter.assign(columnCount, 0.0);
    layer.evaporiteMassPerAreaKilogramsPerSquareMeter.assign(columnCount, 0.0);
    layer.surfaceIronMassPerAreaKilogramsPerSquareMeter.assign(columnCount, 0.0);

    layer.poreFluidMassPerAreaKilogramsPerSquareMeter.assign(columnCount, 0.0);
    layer.dissolvedCarbonateSoluteFraction.assign(columnCount, 0.0F);
    layer.dissolvedSilicaAndIronSoluteFraction.assign(columnCount, 0.0F);
    layer.dissolvedHaliteSaltsSoluteFraction.assign(columnCount, 0.0F);
    layer.dissolvedCarbonateSoluteMassPerAreaKilogramsPerSquareMeter.assign(columnCount, 0.0);
    layer.dissolvedSilicaAndIronSoluteMassPerAreaKilogramsPerSquareMeter.assign(columnCount, 0.0);
    layer.dissolvedHaliteSaltsSoluteMassPerAreaKilogramsPerSquareMeter.assign(columnCount, 0.0);

    layer.porosityFraction.assign(columnCount, 0.0F);
    layer.cementationFraction.assign(columnCount, 1.0F);
    layer.brittleDamageFraction.assign(columnCount, 0.0F);
    layer.fabricCoherenceFraction.assign(columnCount, 0.0F);
    layer.fabricStrikeRadians.assign(columnCount, 0.0F);

    layer.depositionLocalizationFraction.assign(columnCount, 0.0F);
    layer.transportSourceAzimuthRadians.assign(columnCount, 0.0F);
    layer.basalUnconformitySharpness.assign(columnCount, 0.0F);
    layer.depositionTimeGigayears.assign(columnCount, 0.0F);
    layer.causalHistoryEventIdentifier.assign(columnCount, 0U);
}

inline void resizeExposedSurfaceHorizonSummary(ExposedSurfaceHorizonSummary& summary, std::size_t columnCount) {
    summary.exposedThicknessMeters.assign(columnCount, 0.0F);
    summary.exposedCrystallineMaficFraction.assign(columnCount, 0.0F);
    summary.exposedCrystallineFelsicFraction.assign(columnCount, 0.0F);
    summary.exposedCoarseClasticFraction.assign(columnCount, 0.0F);
    summary.exposedFineClasticFraction.assign(columnCount, 0.0F);
    summary.exposedCarbonateFraction.assign(columnCount, 0.0F);
    summary.exposedEvaporiteFraction.assign(columnCount, 0.0F);
    summary.exposedPorosityFraction.assign(columnCount, 0.0F);
    summary.exposedCementationFraction.assign(columnCount, 1.0F);
    summary.exposedBrittleDamageFraction.assign(columnCount, 0.0F);
}

inline void ensureStratigraphySlotCapacity(ColumnStratigraphyState& state, std::uint32_t requiredSlotCount) {
    const std::uint32_t clampedSlots = std::min(requiredSlotCount, maximumStratigraphicUnitsPerColumn);
    while (state.layers.size() < clampedSlots) {
        StratigraphicHorizonLayer layer{};
        resizeStratigraphicHorizonLayer(layer, state.columnCount);
        state.layers.push_back(std::move(layer));
    }
}

inline void initializeColumnStratigraphyState(ColumnStratigraphyState& state, std::uint32_t columnCount,
                                              std::uint32_t initialSlotCount = 1U) {
    state.columnCount = columnCount;
    state.activeUnitCount.assign(columnCount, 0U);
    state.erosionHiatusPending.assign(columnCount, 0U);
    state.layers.clear();
    resizeExposedSurfaceHorizonSummary(state.exposedSurface, columnCount);
    ensureStratigraphySlotCapacity(state, std::max(1U, initialSlotCount));
}

[[nodiscard]] inline std::uint32_t computeMaximumActiveUnitCount(const ColumnStratigraphyState& state) noexcept {
    std::uint8_t maximumActive = 0U;
    for (const std::uint8_t activeCount : state.activeUnitCount) {
        if (activeCount > maximumActive) {
            maximumActive = activeCount;
        }
    }
    return static_cast<std::uint32_t>(maximumActive);
}

// Ensures parallel passes that may open at most additionalSlotsPerColumn new horizons per column never resize
// state.layers concurrently on worker threads.
inline void reserveAdditionalStratigraphySlots(ColumnStratigraphyState& state,
                                               std::uint32_t additionalSlotsPerColumn = 1U) {
    const std::uint32_t currentMaximum = computeMaximumActiveUnitCount(state);
    const std::uint32_t desiredCapacity =
        std::min(maximumStratigraphicUnitsPerColumn, std::max(1U, currentMaximum + additionalSlotsPerColumn));
    ensureStratigraphySlotCapacity(state, desiredCapacity);
}

[[nodiscard]] inline StratigraphicHorizonUnit readStratigraphicHorizonUnit(const ColumnStratigraphyState& state,
                                                                           std::size_t columnIndex,
                                                                           std::uint32_t unitIndex) noexcept {
    const auto& layer = state.layers[unitIndex];
    return StratigraphicHorizonUnit{
        .maficSilicateMassPerAreaKilogramsPerSquareMeter =
            layer.maficSilicateMassPerAreaKilogramsPerSquareMeter[columnIndex],
        .felsicSilicateMassPerAreaKilogramsPerSquareMeter =
            layer.felsicSilicateMassPerAreaKilogramsPerSquareMeter[columnIndex],
        .coarseClasticMassPerAreaKilogramsPerSquareMeter =
            layer.coarseClasticMassPerAreaKilogramsPerSquareMeter[columnIndex],
        .fineClasticMassPerAreaKilogramsPerSquareMeter =
            layer.fineClasticMassPerAreaKilogramsPerSquareMeter[columnIndex],
        .carbonateCarbonDioxideMassPerAreaKilogramsPerSquareMeter =
            layer.carbonateCarbonDioxideMassPerAreaKilogramsPerSquareMeter[columnIndex],
        .evaporiteMassPerAreaKilogramsPerSquareMeter = layer.evaporiteMassPerAreaKilogramsPerSquareMeter[columnIndex],
        .surfaceIronMassPerAreaKilogramsPerSquareMeter =
            layer.surfaceIronMassPerAreaKilogramsPerSquareMeter[columnIndex],
        .poreFluidMassPerAreaKilogramsPerSquareMeter = layer.poreFluidMassPerAreaKilogramsPerSquareMeter[columnIndex],
        .dissolvedCarbonateSoluteFraction = layer.dissolvedCarbonateSoluteFraction[columnIndex],
        .dissolvedSilicaAndIronSoluteFraction = layer.dissolvedSilicaAndIronSoluteFraction[columnIndex],
        .dissolvedHaliteSaltsSoluteFraction = layer.dissolvedHaliteSaltsSoluteFraction[columnIndex],
        .dissolvedCarbonateSoluteMassPerAreaKilogramsPerSquareMeter =
            layer.dissolvedCarbonateSoluteMassPerAreaKilogramsPerSquareMeter[columnIndex],
        .dissolvedSilicaAndIronSoluteMassPerAreaKilogramsPerSquareMeter =
            layer.dissolvedSilicaAndIronSoluteMassPerAreaKilogramsPerSquareMeter[columnIndex],
        .dissolvedHaliteSaltsSoluteMassPerAreaKilogramsPerSquareMeter =
            layer.dissolvedHaliteSaltsSoluteMassPerAreaKilogramsPerSquareMeter[columnIndex],
        .porosityFraction = layer.porosityFraction[columnIndex],
        .cementationFraction = layer.cementationFraction[columnIndex],
        .brittleDamageFraction = layer.brittleDamageFraction[columnIndex],
        .fabricCoherenceFraction = layer.fabricCoherenceFraction[columnIndex],
        .fabricStrikeRadians = layer.fabricStrikeRadians[columnIndex],
        .depositionLocalizationFraction = layer.depositionLocalizationFraction[columnIndex],
        .transportSourceAzimuthRadians = layer.transportSourceAzimuthRadians[columnIndex],
        .basalUnconformitySharpness = layer.basalUnconformitySharpness[columnIndex],
        .depositionTimeGigayears = layer.depositionTimeGigayears[columnIndex],
        .causalHistoryEventIdentifier = layer.causalHistoryEventIdentifier[columnIndex],
    };
}

inline void writeStratigraphicHorizonUnit(ColumnStratigraphyState& state, std::size_t columnIndex,
                                          std::uint32_t unitIndex, const StratigraphicHorizonUnit& unit) noexcept {
    auto& layer = state.layers[unitIndex];
    layer.maficSilicateMassPerAreaKilogramsPerSquareMeter[columnIndex] =
        unit.maficSilicateMassPerAreaKilogramsPerSquareMeter;
    layer.felsicSilicateMassPerAreaKilogramsPerSquareMeter[columnIndex] =
        unit.felsicSilicateMassPerAreaKilogramsPerSquareMeter;
    layer.coarseClasticMassPerAreaKilogramsPerSquareMeter[columnIndex] =
        unit.coarseClasticMassPerAreaKilogramsPerSquareMeter;
    layer.fineClasticMassPerAreaKilogramsPerSquareMeter[columnIndex] =
        unit.fineClasticMassPerAreaKilogramsPerSquareMeter;
    layer.carbonateCarbonDioxideMassPerAreaKilogramsPerSquareMeter[columnIndex] =
        unit.carbonateCarbonDioxideMassPerAreaKilogramsPerSquareMeter;
    layer.evaporiteMassPerAreaKilogramsPerSquareMeter[columnIndex] = unit.evaporiteMassPerAreaKilogramsPerSquareMeter;
    layer.surfaceIronMassPerAreaKilogramsPerSquareMeter[columnIndex] =
        unit.surfaceIronMassPerAreaKilogramsPerSquareMeter;
    layer.poreFluidMassPerAreaKilogramsPerSquareMeter[columnIndex] = unit.poreFluidMassPerAreaKilogramsPerSquareMeter;
    layer.dissolvedCarbonateSoluteFraction[columnIndex] = unit.dissolvedCarbonateSoluteFraction;
    layer.dissolvedSilicaAndIronSoluteFraction[columnIndex] = unit.dissolvedSilicaAndIronSoluteFraction;
    layer.dissolvedHaliteSaltsSoluteFraction[columnIndex] = unit.dissolvedHaliteSaltsSoluteFraction;
    layer.dissolvedCarbonateSoluteMassPerAreaKilogramsPerSquareMeter[columnIndex] =
        unit.dissolvedCarbonateSoluteMassPerAreaKilogramsPerSquareMeter;
    layer.dissolvedSilicaAndIronSoluteMassPerAreaKilogramsPerSquareMeter[columnIndex] =
        unit.dissolvedSilicaAndIronSoluteMassPerAreaKilogramsPerSquareMeter;
    layer.dissolvedHaliteSaltsSoluteMassPerAreaKilogramsPerSquareMeter[columnIndex] =
        unit.dissolvedHaliteSaltsSoluteMassPerAreaKilogramsPerSquareMeter;
    layer.porosityFraction[columnIndex] = unit.porosityFraction;
    layer.cementationFraction[columnIndex] = unit.cementationFraction;
    layer.brittleDamageFraction[columnIndex] = unit.brittleDamageFraction;
    layer.fabricCoherenceFraction[columnIndex] = unit.fabricCoherenceFraction;
    layer.fabricStrikeRadians[columnIndex] = unit.fabricStrikeRadians;
    layer.depositionLocalizationFraction[columnIndex] = unit.depositionLocalizationFraction;
    layer.transportSourceAzimuthRadians[columnIndex] = unit.transportSourceAzimuthRadians;
    layer.basalUnconformitySharpness[columnIndex] = unit.basalUnconformitySharpness;
    layer.depositionTimeGigayears[columnIndex] = unit.depositionTimeGigayears;
    layer.causalHistoryEventIdentifier[columnIndex] = unit.causalHistoryEventIdentifier;
}

inline void clearStratigraphicHorizonSlot(ColumnStratigraphyState& state, std::size_t columnIndex,
                                          std::uint32_t unitIndex) noexcept {
    writeStratigraphicHorizonUnit(state, columnIndex, unitIndex, StratigraphicHorizonUnit{});
}

[[nodiscard]] inline StratigraphicHorizonUnit readExposedTopHorizonUnit(const ColumnStratigraphyState& state,
                                                                        std::size_t columnIndex) noexcept {
    if (columnIndex >= state.activeUnitCount.size()) {
        return StratigraphicHorizonUnit{};
    }
    const std::uint8_t activeCount = state.activeUnitCount[columnIndex];
    if (activeCount == 0U || activeCount > state.layers.size()) {
        return StratigraphicHorizonUnit{};
    }
    return readStratigraphicHorizonUnit(state, columnIndex, static_cast<std::uint32_t>(activeCount - 1U));
}

} // namespace derivean::simulation::columnStratigraphy
