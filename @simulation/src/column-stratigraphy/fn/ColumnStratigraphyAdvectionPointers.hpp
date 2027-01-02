#pragma once

#include "column-stratigraphy/constant/ColumnStratigraphyConstants.hpp"
#include "column-stratigraphy/fn/ColumnStratigraphyLayerPointers.hpp"
#include "column-stratigraphy/schema/ColumnStratigraphyState.hpp"
#include "column-stratigraphy/schema/StratigraphicHorizonUnit.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <type_traits>

namespace derivean::simulation::columnStratigraphy::detail {

template <bool IsConst> struct StratigraphicLayerAdvectionPointers {
    using DoublePointer = std::conditional_t<IsConst, const double*, double*>;
    using FloatPointer = std::conditional_t<IsConst, const float*, float*>;
    using EventIdentifierPointer = std::conditional_t<IsConst, const std::uint64_t*, std::uint64_t*>;

    DoublePointer maficMassPerArea = nullptr;
    DoublePointer felsicMassPerArea = nullptr;
    DoublePointer coarseClasticMassPerArea = nullptr;
    DoublePointer fineClasticMassPerArea = nullptr;
    DoublePointer carbonateCarbonDioxideMassPerArea = nullptr;
    DoublePointer evaporiteMassPerArea = nullptr;
    DoublePointer surfaceIronMassPerArea = nullptr;
    DoublePointer poreFluidMassPerArea = nullptr;
    DoublePointer dissolvedCarbonateSoluteMassPerArea = nullptr;
    DoublePointer dissolvedSilicaAndIronSoluteMassPerArea = nullptr;
    DoublePointer dissolvedHaliteSaltsSoluteMassPerArea = nullptr;
    FloatPointer porosityFraction = nullptr;
    FloatPointer cementationFraction = nullptr;
    FloatPointer brittleDamageFraction = nullptr;
    FloatPointer fabricCoherenceFraction = nullptr;
    FloatPointer fabricStrikeRadians = nullptr;
    FloatPointer depositionLocalizationFraction = nullptr;
    FloatPointer transportSourceAzimuthRadians = nullptr;
    FloatPointer basalUnconformitySharpness = nullptr;
    FloatPointer depositionTimeGigayears = nullptr;
    EventIdentifierPointer causalHistoryEventIdentifier = nullptr;
};

using StratigraphicLayerAdvectionReadPointers = StratigraphicLayerAdvectionPointers<true>;
using StratigraphicLayerAdvectionWritePointers = StratigraphicLayerAdvectionPointers<false>;

template <bool IsConst, typename LayerType>
[[nodiscard]] inline StratigraphicLayerAdvectionPointers<IsConst> buildSingleAdvectionLayerPointers(
    LayerType& layer) noexcept {
    StratigraphicLayerAdvectionPointers<IsConst> pointers{};
    assignCoreStratigraphicLayerPointers(layer, pointers);
    pointers.fabricCoherenceFraction = layer.fabricCoherenceFraction.data();
    pointers.fabricStrikeRadians = layer.fabricStrikeRadians.data();
    pointers.depositionLocalizationFraction = layer.depositionLocalizationFraction.data();
    pointers.transportSourceAzimuthRadians = layer.transportSourceAzimuthRadians.data();
    pointers.basalUnconformitySharpness = layer.basalUnconformitySharpness.data();
    pointers.depositionTimeGigayears = layer.depositionTimeGigayears.data();
    pointers.causalHistoryEventIdentifier = layer.causalHistoryEventIdentifier.data();
    return pointers;
}

template <bool IsConst, typename StateType>
[[nodiscard]] inline std::uint32_t buildAdvectionLayerPointerTable(
    StateType& state, std::array<StratigraphicLayerAdvectionPointers<IsConst>, maximumStratigraphicUnitsPerColumn>&
                          pointersOut) noexcept {
    const std::uint32_t layerCount =
        std::min(maximumStratigraphicUnitsPerColumn, static_cast<std::uint32_t>(state.layers.size()));
    for (std::uint32_t unitIndex = 0U; unitIndex < layerCount; ++unitIndex) {
        pointersOut[unitIndex] = buildSingleAdvectionLayerPointers<IsConst>(state.layers[unitIndex]);
    }
    return layerCount;
}

struct StratigraphyAdvectionCommitPointers {
    std::array<StratigraphicLayerAdvectionReadPointers, maximumStratigraphicUnitsPerColumn> snapshotLayers{};
    std::array<StratigraphicLayerAdvectionWritePointers, maximumStratigraphicUnitsPerColumn> destinationLayers{};
    std::array<StratigraphicLayerReadPointers, maximumStratigraphicUnitsPerColumn> destinationDerivedLayers{};
    std::uint32_t snapshotLayerCount = 0U;
    std::uint32_t destinationLayerCount = 0U;
};

[[nodiscard]] inline StratigraphyAdvectionCommitPointers buildStratigraphyAdvectionCommitPointers(
    ColumnStratigraphyState& destination, const ColumnStratigraphyState& snapshot) noexcept {
    StratigraphyAdvectionCommitPointers commitPointers{};
    commitPointers.snapshotLayerCount = buildAdvectionLayerPointerTable<true>(snapshot, commitPointers.snapshotLayers);
    commitPointers.destinationLayerCount =
        buildAdvectionLayerPointerTable<false>(destination, commitPointers.destinationLayers);
    for (std::uint32_t unitIndex = 0U; unitIndex < commitPointers.destinationLayerCount; ++unitIndex) {
        commitPointers.destinationDerivedLayers[unitIndex] = buildLayerReadPointers(destination.layers[unitIndex]);
    }
    return commitPointers;
}

inline void writeStratigraphicHorizonUnitViaPointers(const StratigraphicLayerAdvectionWritePointers& layer,
                                                     std::size_t columnIndex,
                                                     const StratigraphicHorizonUnit& unit) noexcept {
    layer.maficMassPerArea[columnIndex] = unit.maficSilicateMassPerAreaKilogramsPerSquareMeter;
    layer.felsicMassPerArea[columnIndex] = unit.felsicSilicateMassPerAreaKilogramsPerSquareMeter;
    layer.coarseClasticMassPerArea[columnIndex] = unit.coarseClasticMassPerAreaKilogramsPerSquareMeter;
    layer.fineClasticMassPerArea[columnIndex] = unit.fineClasticMassPerAreaKilogramsPerSquareMeter;
    layer.carbonateCarbonDioxideMassPerArea[columnIndex] =
        unit.carbonateCarbonDioxideMassPerAreaKilogramsPerSquareMeter;
    layer.evaporiteMassPerArea[columnIndex] = unit.evaporiteMassPerAreaKilogramsPerSquareMeter;
    layer.surfaceIronMassPerArea[columnIndex] = unit.surfaceIronMassPerAreaKilogramsPerSquareMeter;
    layer.poreFluidMassPerArea[columnIndex] = unit.poreFluidMassPerAreaKilogramsPerSquareMeter;
    layer.dissolvedCarbonateSoluteMassPerArea[columnIndex] =
        unit.dissolvedCarbonateSoluteMassPerAreaKilogramsPerSquareMeter;
    layer.dissolvedSilicaAndIronSoluteMassPerArea[columnIndex] =
        unit.dissolvedSilicaAndIronSoluteMassPerAreaKilogramsPerSquareMeter;
    layer.dissolvedHaliteSaltsSoluteMassPerArea[columnIndex] =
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

inline void copyStratigraphicHorizonSlotViaPointers(const StratigraphicLayerAdvectionReadPointers& source,
                                                    const StratigraphicLayerAdvectionWritePointers& destination,
                                                    std::size_t columnIndex) noexcept {
    destination.maficMassPerArea[columnIndex] = source.maficMassPerArea[columnIndex];
    destination.felsicMassPerArea[columnIndex] = source.felsicMassPerArea[columnIndex];
    destination.coarseClasticMassPerArea[columnIndex] = source.coarseClasticMassPerArea[columnIndex];
    destination.fineClasticMassPerArea[columnIndex] = source.fineClasticMassPerArea[columnIndex];
    destination.carbonateCarbonDioxideMassPerArea[columnIndex] = source.carbonateCarbonDioxideMassPerArea[columnIndex];
    destination.evaporiteMassPerArea[columnIndex] = source.evaporiteMassPerArea[columnIndex];
    destination.surfaceIronMassPerArea[columnIndex] = source.surfaceIronMassPerArea[columnIndex];
    destination.poreFluidMassPerArea[columnIndex] = source.poreFluidMassPerArea[columnIndex];
    destination.dissolvedCarbonateSoluteMassPerArea[columnIndex] =
        source.dissolvedCarbonateSoluteMassPerArea[columnIndex];
    destination.dissolvedSilicaAndIronSoluteMassPerArea[columnIndex] =
        source.dissolvedSilicaAndIronSoluteMassPerArea[columnIndex];
    destination.dissolvedHaliteSaltsSoluteMassPerArea[columnIndex] =
        source.dissolvedHaliteSaltsSoluteMassPerArea[columnIndex];
    destination.porosityFraction[columnIndex] = source.porosityFraction[columnIndex];
    destination.cementationFraction[columnIndex] = source.cementationFraction[columnIndex];
    destination.brittleDamageFraction[columnIndex] = source.brittleDamageFraction[columnIndex];
    destination.fabricCoherenceFraction[columnIndex] = source.fabricCoherenceFraction[columnIndex];
    destination.fabricStrikeRadians[columnIndex] = source.fabricStrikeRadians[columnIndex];
    destination.depositionLocalizationFraction[columnIndex] = source.depositionLocalizationFraction[columnIndex];
    destination.transportSourceAzimuthRadians[columnIndex] = source.transportSourceAzimuthRadians[columnIndex];
    destination.basalUnconformitySharpness[columnIndex] = source.basalUnconformitySharpness[columnIndex];
    destination.depositionTimeGigayears[columnIndex] = source.depositionTimeGigayears[columnIndex];
    destination.causalHistoryEventIdentifier[columnIndex] = source.causalHistoryEventIdentifier[columnIndex];
}

inline void imprintTectonicDamageAndFabricWithPointers(
    const StratigraphicLayerAdvectionWritePointers* destinationLayers, std::uint32_t activeCount,
    std::size_t columnIndex, double columnBrittleDamage, double columnLithosphereFabric,
    double plateVelocityEastMetersPerSecond, double plateVelocityNorthMetersPerSecond) noexcept {
    const float clampedDamage = static_cast<float>(std::clamp(columnBrittleDamage, 0.0, 1.0));
    const float clampedCoherence = static_cast<float>(std::clamp(std::abs(columnLithosphereFabric), 0.0, 1.0));
    if (clampedDamage <= 0.0F && clampedCoherence <= 0.0F) {
        return;
    }
    bool strikeComputed = false;
    float strike = 0.0F;
    for (std::uint32_t unitIndex = 0U; unitIndex < activeCount; ++unitIndex) {
        const auto& layer = destinationLayers[unitIndex];
        if (clampedDamage > layer.brittleDamageFraction[columnIndex]) {
            layer.brittleDamageFraction[columnIndex] = clampedDamage;
        }
        if (clampedCoherence > layer.fabricCoherenceFraction[columnIndex]) {
            if (!strikeComputed) {
                strike = (plateVelocityEastMetersPerSecond != 0.0 || plateVelocityNorthMetersPerSecond != 0.0)
                             ? static_cast<float>(
                                   std::atan2(plateVelocityNorthMetersPerSecond, plateVelocityEastMetersPerSecond))
                             : 0.0F;
                strikeComputed = true;
            }
            layer.fabricCoherenceFraction[columnIndex] = clampedCoherence;
            layer.fabricStrikeRadians[columnIndex] = strike;
        }
    }
}

} // namespace derivean::simulation::columnStratigraphy::detail
