#pragma once

#include "column-stratigraphy/constant/ColumnStratigraphyConstants.hpp"
#include "column-stratigraphy/fn/ColumnStratigraphyAdvectionPointers.hpp"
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
    // Authoritative dissolved solute masses in double precision carry exact speciation; keep legacy float fraction
    // vectors unallocated (derived on demand in readStratigraphicHorizonUnit) to save ~12 B/cell/layer (~31.5 MB @ L6).
    layer.dissolvedCarbonateSoluteFraction.clear();
    layer.dissolvedSilicaAndIronSoluteFraction.clear();
    layer.dissolvedHaliteSaltsSoluteFraction.clear();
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
    summary.exposedCementationFraction.assign(columnCount, 1.0F);
}

inline void resizeColumnStratigraphyEvaporiteAndSoluteTotals(ColumnStratigraphyEvaporiteAndSoluteTotals& totals,
                                                             std::size_t columnCount) {
    totals.evaporiteMassPerAreaKilogramsPerSquareMeter.assign(columnCount, 0.0);
    totals.dissolvedCarbonateSoluteMassPerAreaKilogramsPerSquareMeter.assign(columnCount, 0.0);
    totals.dissolvedSilicaAndIronSoluteMassPerAreaKilogramsPerSquareMeter.assign(columnCount, 0.0);
    totals.dissolvedHaliteSaltsSoluteMassPerAreaKilogramsPerSquareMeter.assign(columnCount, 0.0);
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
    resizeColumnStratigraphyEvaporiteAndSoluteTotals(state.evaporiteAndSoluteTotals, columnCount);
    state.deferExposedSurfaceRefresh = false;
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
    const double poreFluid = layer.poreFluidMassPerAreaKilogramsPerSquareMeter[columnIndex];
    const double carbonateSolute = layer.dissolvedCarbonateSoluteMassPerAreaKilogramsPerSquareMeter[columnIndex];
    const double silicaSolute = layer.dissolvedSilicaAndIronSoluteMassPerAreaKilogramsPerSquareMeter[columnIndex];
    const double haliteSolute = layer.dissolvedHaliteSaltsSoluteMassPerAreaKilogramsPerSquareMeter[columnIndex];
    float carbonateFraction = 0.0F;
    float silicaFraction = 0.0F;
    float haliteFraction = 0.0F;
    if (columnIndex < layer.dissolvedCarbonateSoluteFraction.size() &&
        columnIndex < layer.dissolvedSilicaAndIronSoluteFraction.size() &&
        columnIndex < layer.dissolvedHaliteSaltsSoluteFraction.size()) {
        carbonateFraction = layer.dissolvedCarbonateSoluteFraction[columnIndex];
        silicaFraction = layer.dissolvedSilicaAndIronSoluteFraction[columnIndex];
        haliteFraction = layer.dissolvedHaliteSaltsSoluteFraction[columnIndex];
    } else if (poreFluid > 0.0) {
        const double totalSolution = poreFluid + carbonateSolute + silicaSolute + haliteSolute;
        if (totalSolution > 0.0) {
            carbonateFraction = static_cast<float>(carbonateSolute / totalSolution);
            silicaFraction = static_cast<float>(silicaSolute / totalSolution);
            haliteFraction = static_cast<float>(haliteSolute / totalSolution);
        }
    }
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
        .poreFluidMassPerAreaKilogramsPerSquareMeter = poreFluid,
        .dissolvedCarbonateSoluteFraction = carbonateFraction,
        .dissolvedSilicaAndIronSoluteFraction = silicaFraction,
        .dissolvedHaliteSaltsSoluteFraction = haliteFraction,
        .dissolvedCarbonateSoluteMassPerAreaKilogramsPerSquareMeter = carbonateSolute,
        .dissolvedSilicaAndIronSoluteMassPerAreaKilogramsPerSquareMeter = silicaSolute,
        .dissolvedHaliteSaltsSoluteMassPerAreaKilogramsPerSquareMeter = haliteSolute,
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
    detail::writeStratigraphicHorizonUnitViaPointers(
        detail::buildSingleAdvectionLayerPointers<false>(state.layers[unitIndex]), columnIndex, unit);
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
