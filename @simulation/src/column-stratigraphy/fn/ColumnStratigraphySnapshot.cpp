#include "column-stratigraphy/fn/ColumnStratigraphyAdvection.hpp"

#include "column-stratigraphy/fn/ColumnStratigraphyAccess.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <utility>

namespace derivean::simulation::columnStratigraphy {
namespace {

template <typename ElementType>
void copySliceRange(const std::vector<ElementType>& source, std::vector<ElementType>& destination,
                    std::size_t beginIndex, std::size_t elementCount) noexcept {
    std::copy_n(source.data() + beginIndex, elementCount, destination.data() + beginIndex);
}

void copyStratigraphicHorizonLayerRange(const StratigraphicHorizonLayer& source, StratigraphicHorizonLayer& destination,
                                        std::size_t beginIndex, std::size_t elementCount) noexcept {
    copySliceRange(source.maficSilicateMassPerAreaKilogramsPerSquareMeter,
                   destination.maficSilicateMassPerAreaKilogramsPerSquareMeter, beginIndex, elementCount);
    copySliceRange(source.felsicSilicateMassPerAreaKilogramsPerSquareMeter,
                   destination.felsicSilicateMassPerAreaKilogramsPerSquareMeter, beginIndex, elementCount);
    copySliceRange(source.coarseClasticMassPerAreaKilogramsPerSquareMeter,
                   destination.coarseClasticMassPerAreaKilogramsPerSquareMeter, beginIndex, elementCount);
    copySliceRange(source.fineClasticMassPerAreaKilogramsPerSquareMeter,
                   destination.fineClasticMassPerAreaKilogramsPerSquareMeter, beginIndex, elementCount);
    copySliceRange(source.carbonateCarbonDioxideMassPerAreaKilogramsPerSquareMeter,
                   destination.carbonateCarbonDioxideMassPerAreaKilogramsPerSquareMeter, beginIndex, elementCount);
    copySliceRange(source.evaporiteMassPerAreaKilogramsPerSquareMeter,
                   destination.evaporiteMassPerAreaKilogramsPerSquareMeter, beginIndex, elementCount);
    copySliceRange(source.surfaceIronMassPerAreaKilogramsPerSquareMeter,
                   destination.surfaceIronMassPerAreaKilogramsPerSquareMeter, beginIndex, elementCount);
    copySliceRange(source.poreFluidMassPerAreaKilogramsPerSquareMeter,
                   destination.poreFluidMassPerAreaKilogramsPerSquareMeter, beginIndex, elementCount);
    if (source.dissolvedCarbonateSoluteFraction.size() >= beginIndex + elementCount &&
        destination.dissolvedCarbonateSoluteFraction.size() >= beginIndex + elementCount) {
        copySliceRange(source.dissolvedCarbonateSoluteFraction, destination.dissolvedCarbonateSoluteFraction,
                       beginIndex, elementCount);
    }
    if (source.dissolvedSilicaAndIronSoluteFraction.size() >= beginIndex + elementCount &&
        destination.dissolvedSilicaAndIronSoluteFraction.size() >= beginIndex + elementCount) {
        copySliceRange(source.dissolvedSilicaAndIronSoluteFraction, destination.dissolvedSilicaAndIronSoluteFraction,
                       beginIndex, elementCount);
    }
    if (source.dissolvedHaliteSaltsSoluteFraction.size() >= beginIndex + elementCount &&
        destination.dissolvedHaliteSaltsSoluteFraction.size() >= beginIndex + elementCount) {
        copySliceRange(source.dissolvedHaliteSaltsSoluteFraction, destination.dissolvedHaliteSaltsSoluteFraction,
                       beginIndex, elementCount);
    }
    copySliceRange(source.dissolvedCarbonateSoluteMassPerAreaKilogramsPerSquareMeter,
                   destination.dissolvedCarbonateSoluteMassPerAreaKilogramsPerSquareMeter, beginIndex, elementCount);
    copySliceRange(source.dissolvedSilicaAndIronSoluteMassPerAreaKilogramsPerSquareMeter,
                   destination.dissolvedSilicaAndIronSoluteMassPerAreaKilogramsPerSquareMeter, beginIndex,
                   elementCount);
    copySliceRange(source.dissolvedHaliteSaltsSoluteMassPerAreaKilogramsPerSquareMeter,
                   destination.dissolvedHaliteSaltsSoluteMassPerAreaKilogramsPerSquareMeter, beginIndex, elementCount);
    copySliceRange(source.porosityFraction, destination.porosityFraction, beginIndex, elementCount);
    copySliceRange(source.cementationFraction, destination.cementationFraction, beginIndex, elementCount);
    copySliceRange(source.brittleDamageFraction, destination.brittleDamageFraction, beginIndex, elementCount);
    copySliceRange(source.fabricCoherenceFraction, destination.fabricCoherenceFraction, beginIndex, elementCount);
    copySliceRange(source.fabricStrikeRadians, destination.fabricStrikeRadians, beginIndex, elementCount);
    copySliceRange(source.depositionLocalizationFraction, destination.depositionLocalizationFraction, beginIndex,
                   elementCount);
    copySliceRange(source.transportSourceAzimuthRadians, destination.transportSourceAzimuthRadians, beginIndex,
                   elementCount);
    copySliceRange(source.basalUnconformitySharpness, destination.basalUnconformitySharpness, beginIndex, elementCount);
    copySliceRange(source.depositionTimeGigayears, destination.depositionTimeGigayears, beginIndex, elementCount);
    copySliceRange(source.causalHistoryEventIdentifier, destination.causalHistoryEventIdentifier, beginIndex,
                   elementCount);
}

} // namespace

void preparePingPongStratigraphyBuffers(const ColumnStratigraphyState& active, ColumnStratigraphyState& pingPong,
                                        std::vector<StratigraphicHorizonLayer>& spareLayers) {
    const std::size_t targetLayerCount = active.layers.size();
    const bool geometryChanged = (pingPong.columnCount != active.columnCount) ||
                                 (pingPong.activeUnitCount.size() != active.activeUnitCount.size());
    if (geometryChanged) {
        while (!pingPong.layers.empty()) {
            spareLayers.push_back(std::move(pingPong.layers.back()));
            pingPong.layers.pop_back();
        }
        pingPong.columnCount = active.columnCount;
        pingPong.activeUnitCount.assign(active.columnCount, 0U);
    }
    bool shrankLayerCount = false;
    while (pingPong.layers.size() > targetLayerCount) {
        spareLayers.push_back(std::move(pingPong.layers.back()));
        pingPong.layers.pop_back();
        shrankLayerCount = true;
    }
    if (shrankLayerCount) {
        const auto clampedLimit = static_cast<std::uint8_t>(targetLayerCount);
        for (std::uint8_t& activeCount : pingPong.activeUnitCount) {
            if (activeCount > clampedLimit) {
                activeCount = clampedLimit;
            }
        }
    }
    while (pingPong.layers.size() < targetLayerCount) {
        StratigraphicHorizonLayer layer{};
        if (!spareLayers.empty()) {
            layer = std::move(spareLayers.back());
            spareLayers.pop_back();
        }
        resizeStratigraphicHorizonLayer(layer, active.columnCount);
        pingPong.layers.push_back(std::move(layer));
    }
}

void swapActiveStratigraphyLayersWithPingPong(ColumnStratigraphyState& active,
                                              ColumnStratigraphyState& pingPong) noexcept {
    active.activeUnitCount.swap(pingPong.activeUnitCount);
    active.layers.swap(pingPong.layers);
}

void copyUnmutatedColumnStratigraphyFromSnapshot(const ColumnStratigraphyState& snapshot,
                                                 ColumnStratigraphyState& destination,
                                                 std::size_t columnIndex) noexcept {
    const std::uint32_t sourceActiveCount = std::min(static_cast<std::uint32_t>(snapshot.activeUnitCount[columnIndex]),
                                                     static_cast<std::uint32_t>(snapshot.layers.size()));
    const std::uint32_t previousDestinationActive =
        std::min(static_cast<std::uint32_t>(destination.activeUnitCount[columnIndex]),
                 static_cast<std::uint32_t>(destination.layers.size()));
    for (std::uint32_t unitIndex = 0U; unitIndex < sourceActiveCount; ++unitIndex) {
        writeStratigraphicHorizonUnit(destination, columnIndex, unitIndex,
                                      readStratigraphicHorizonUnit(snapshot, columnIndex, unitIndex));
    }
    for (std::uint32_t clearIndex = sourceActiveCount; clearIndex < previousDestinationActive; ++clearIndex) {
        clearStratigraphicHorizonSlot(destination, columnIndex, clearIndex);
    }
    destination.activeUnitCount[columnIndex] = snapshot.activeUnitCount[columnIndex];
}

void prepareActiveStratigraphySnapshotCapacity(const ColumnStratigraphyState& source,
                                               ColumnStratigraphyState& destination) {
    const std::uint32_t activeLayerCount = std::max(1U, computeMaximumActiveUnitCount(source));
    const std::size_t requiredLayers = std::min(static_cast<std::size_t>(activeLayerCount), source.layers.size());
    if (destination.columnCount != source.columnCount ||
        destination.activeUnitCount.size() != source.activeUnitCount.size()) {
        initializeColumnStratigraphyState(destination, source.columnCount, static_cast<std::uint32_t>(requiredLayers));
    } else if (destination.layers.size() < requiredLayers) {
        ensureStratigraphySlotCapacity(destination, static_cast<std::uint32_t>(requiredLayers));
    }
}

void copyActiveStratigraphySnapshotRange(const ColumnStratigraphyState& source, ColumnStratigraphyState& destination,
                                         std::size_t beginColumnIndex, std::size_t endColumnIndex) noexcept {
    const std::size_t maximumLayerCount = std::min(source.layers.size(), destination.layers.size());
    const std::size_t clampedEnd = std::min(endColumnIndex, source.activeUnitCount.size());
    if (beginColumnIndex >= clampedEnd) {
        return;
    }
    const std::size_t elementCount = clampedEnd - beginColumnIndex;
    copySliceRange(source.activeUnitCount, destination.activeUnitCount, beginColumnIndex, elementCount);
    copySliceRange(source.erosionHiatusPending, destination.erosionHiatusPending, beginColumnIndex, elementCount);
    if (source.evaporiteAndSoluteTotals.evaporiteMassPerAreaKilogramsPerSquareMeter.size() >= clampedEnd &&
        destination.evaporiteAndSoluteTotals.evaporiteMassPerAreaKilogramsPerSquareMeter.size() >= clampedEnd) {
        copySliceRange(source.evaporiteAndSoluteTotals.evaporiteMassPerAreaKilogramsPerSquareMeter,
                       destination.evaporiteAndSoluteTotals.evaporiteMassPerAreaKilogramsPerSquareMeter,
                       beginColumnIndex, elementCount);
        copySliceRange(source.evaporiteAndSoluteTotals.dissolvedCarbonateSoluteMassPerAreaKilogramsPerSquareMeter,
                       destination.evaporiteAndSoluteTotals.dissolvedCarbonateSoluteMassPerAreaKilogramsPerSquareMeter,
                       beginColumnIndex, elementCount);
        copySliceRange(
            source.evaporiteAndSoluteTotals.dissolvedSilicaAndIronSoluteMassPerAreaKilogramsPerSquareMeter,
            destination.evaporiteAndSoluteTotals.dissolvedSilicaAndIronSoluteMassPerAreaKilogramsPerSquareMeter,
            beginColumnIndex, elementCount);
        copySliceRange(
            source.evaporiteAndSoluteTotals.dissolvedHaliteSaltsSoluteMassPerAreaKilogramsPerSquareMeter,
            destination.evaporiteAndSoluteTotals.dissolvedHaliteSaltsSoluteMassPerAreaKilogramsPerSquareMeter,
            beginColumnIndex, elementCount);
    }

    std::uint8_t chunkMaximumActive = 0U;
    const std::uint8_t* activePointer = source.activeUnitCount.data() + beginColumnIndex;
    for (std::size_t offset = 0U; offset < elementCount; ++offset) {
        chunkMaximumActive = std::max(chunkMaximumActive, activePointer[offset]);
    }
    const std::size_t layerCopyCount = std::min(static_cast<std::size_t>(chunkMaximumActive), maximumLayerCount);
    for (std::size_t layerIndex = 0U; layerIndex < layerCopyCount; ++layerIndex) {
        copyStratigraphicHorizonLayerRange(source.layers[layerIndex], destination.layers[layerIndex], beginColumnIndex,
                                           elementCount);
    }
}

void copyActiveStratigraphySnapshot(const ColumnStratigraphyState& source, ColumnStratigraphyState& destination) {
    prepareActiveStratigraphySnapshotCapacity(source, destination);
    copyActiveStratigraphySnapshotRange(source, destination, 0U, source.activeUnitCount.size());
}

void imprintTectonicDamageAndFabricOnColumnStratigraphy(ColumnStratigraphyState& state, std::size_t columnIndex,
                                                        double columnBrittleDamage, double columnLithosphereFabric,
                                                        double plateVelocityEastMetersPerSecond,
                                                        double plateVelocityNorthMetersPerSecond) noexcept {
    if (columnIndex >= state.activeUnitCount.size()) {
        return;
    }
    const std::uint32_t activeCount = std::min(static_cast<std::uint32_t>(state.activeUnitCount[columnIndex]),
                                               static_cast<std::uint32_t>(state.layers.size()));
    const float clampedDamage = static_cast<float>(std::clamp(columnBrittleDamage, 0.0, 1.0));
    const float clampedCoherence = static_cast<float>(std::clamp(std::abs(columnLithosphereFabric), 0.0, 1.0));
    if (clampedDamage <= 0.0F && clampedCoherence <= 0.0F) {
        return;
    }
    bool strikeComputed = false;
    float strike = 0.0F;
    for (std::uint32_t unitIndex = 0U; unitIndex < activeCount; ++unitIndex) {
        auto& layer = state.layers[unitIndex];
        layer.brittleDamageFraction[columnIndex] = std::max(layer.brittleDamageFraction[columnIndex], clampedDamage);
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

} // namespace derivean::simulation::columnStratigraphy
