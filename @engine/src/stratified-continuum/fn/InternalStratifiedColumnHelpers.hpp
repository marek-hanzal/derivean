#pragma once

#include "matter/fn/MaterialTotals.hpp"
#include "stratified-continuum/constant/StratifiedContinuumConstants.hpp"
#include "stratified-continuum/fn/EvaluatePoreContinuumLaws.hpp"
#include "stratified-continuum/schema/FlatColumnBucketArena.hpp"
#include "stratified-continuum/schema/StratifiedColumnSpan.hpp"
#include "stratified-continuum/schema/StratifiedContinuumMaterialCatalog.hpp"
#include "stratified-continuum/schema/StratifiedMatterVolume.hpp"
#include "stratified-continuum/schema/StratifiedVolumeBoundaryFluxes.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <span>
#include <utility>
#include <vector>

namespace derivean::engine::stratifiedContinuum::detail {

inline constexpr std::array<std::pair<std::int64_t, std::int64_t>, 4U> cardinalNeighborOffsets{{
    {-1, 0},
    {1, 0},
    {0, -1},
    {0, 1},
}};

template <typename Callback>
void runDeterministicIndexBatch(std::size_t itemCount, core::WorkQueue* workQueue, Callback&& callback) {
    if (workQueue != nullptr && workQueue->threadCount() > 1U && itemCount > 1U) {
        workQueue->runBatch(itemCount, callback);
    } else {
        for (std::size_t itemIndex = 0U; itemIndex < itemCount; ++itemIndex) {
            callback(itemIndex);
        }
    }
}

[[nodiscard]] inline double computeSpanTotalArealMassKilogramsPerSquareMeter(
    const StratifiedColumnSpan& span) noexcept {
    double totalMass = std::max(0.0, span.solidMassKilogramsPerSquareMeter) +
                       std::max(0.0, span.poreFluid.carrierFluidMassKilogramsPerSquareMeter);
    for (std::size_t speciesIndex = 0U; speciesIndex < maximumReactiveSoluteSpeciesCount; ++speciesIndex) {
        totalMass += std::max(0.0, span.poreFluid.dissolvedSoluteMassKilogramsPerSquareMeter[speciesIndex]);
    }
    return totalMass;
}

template <typename Visitor>
void forEachValidCardinalNeighborColumn(std::size_t columnIndex, const StratifiedMatterVolume& volume,
                                        Visitor&& visitor) noexcept {
    const std::int64_t originEast = static_cast<std::int64_t>(columnIndex % volume.columnCountEast);
    const std::int64_t originNorth = static_cast<std::int64_t>(columnIndex / volume.columnCountEast);
    for (const auto& [deltaEast, deltaNorth] : cardinalNeighborOffsets) {
        const std::int64_t neighborEastIndex = originEast + deltaEast;
        const std::int64_t neighborNorthIndex = originNorth + deltaNorth;
        if (neighborEastIndex < 0 || neighborNorthIndex < 0 ||
            neighborEastIndex >= static_cast<std::int64_t>(volume.columnCountEast) ||
            neighborNorthIndex >= static_cast<std::int64_t>(volume.columnCountNorth)) {
            continue;
        }
        const std::size_t neighborColumnIndex =
            static_cast<std::size_t>(neighborNorthIndex) * static_cast<std::size_t>(volume.columnCountEast) +
            static_cast<std::size_t>(neighborEastIndex);
        visitor(deltaEast, deltaNorth, neighborColumnIndex);
    }
}

template <typename Visitor>
void forEachOverlappingNeighborSpan(std::size_t columnIndex, const StratifiedColumnSpan& span,
                                    const StratifiedMatterVolume& volume, std::int64_t deltaEast,
                                    std::int64_t deltaNorth, Visitor&& visitor) noexcept {
    const std::int64_t neighborEastIndex = static_cast<std::int64_t>(columnIndex % volume.columnCountEast) + deltaEast;
    const std::int64_t neighborNorthIndex =
        static_cast<std::int64_t>(columnIndex / volume.columnCountEast) + deltaNorth;
    if (neighborEastIndex < 0 || neighborNorthIndex < 0 ||
        neighborEastIndex >= static_cast<std::int64_t>(volume.columnCountEast) ||
        neighborNorthIndex >= static_cast<std::int64_t>(volume.columnCountNorth)) {
        return;
    }
    const std::size_t neighborColumnIndex =
        static_cast<std::size_t>(neighborNorthIndex) * static_cast<std::size_t>(volume.columnCountEast) +
        static_cast<std::size_t>(neighborEastIndex);
    for (std::size_t neighborSpanIndex = volume.columnSpanOffsets[neighborColumnIndex];
         neighborSpanIndex < volume.columnSpanOffsets[neighborColumnIndex + 1U]; ++neighborSpanIndex) {
        const StratifiedColumnSpan& neighborSpan = volume.spans[neighborSpanIndex];
        const double overlapHeightMeters = std::min(span.topElevationMeters, neighborSpan.topElevationMeters) -
                                           std::max(span.bottomElevationMeters, neighborSpan.bottomElevationMeters);
        if (overlapHeightMeters > verticalContactToleranceMeters) {
            visitor(neighborSpanIndex, overlapHeightMeters);
        }
    }
}

template <typename ColumnContainer>
inline void packCanonicalColumnSpansIntoVolume(const ColumnContainer& perColumnSpans, StratifiedMatterVolume& volume) {
    const std::size_t columnCount =
        static_cast<std::size_t>(volume.columnCountEast) * static_cast<std::size_t>(volume.columnCountNorth);
    volume.columnSpanOffsets.resize(columnCount + 1U, 0U);
    std::size_t totalSpanCount = 0U;
    for (std::size_t columnIndex = 0U; columnIndex < columnCount; ++columnIndex) {
        volume.columnSpanOffsets[columnIndex] = static_cast<std::uint32_t>(totalSpanCount);
        totalSpanCount += perColumnSpans[columnIndex].size();
    }
    volume.columnSpanOffsets[columnCount] = static_cast<std::uint32_t>(totalSpanCount);
    volume.spans.clear();
    volume.spans.reserve(totalSpanCount);
    for (std::size_t columnIndex = 0U; columnIndex < columnCount; ++columnIndex) {
        const auto& columnSpans = perColumnSpans[columnIndex];
        volume.spans.insert(volume.spans.end(), columnSpans.begin(), columnSpans.end());
    }
}

inline void packChunkedColumnSpansIntoVolume(const FlatChunkedColumnArena<StratifiedColumnSpan>& arena,
                                             StratifiedMatterVolume& volume) {
    const std::size_t columnCount =
        static_cast<std::size_t>(volume.columnCountEast) * static_cast<std::size_t>(volume.columnCountNorth);
    volume.columnSpanOffsets.resize(columnCount + 1U, 0U);
    std::size_t totalSpanCount = 0U;
    for (std::size_t columnIndex = 0U; columnIndex < columnCount; ++columnIndex) {
        volume.columnSpanOffsets[columnIndex] = static_cast<std::uint32_t>(totalSpanCount);
        totalSpanCount += arena.columnElementCounts[columnIndex];
    }
    volume.columnSpanOffsets[columnCount] = static_cast<std::uint32_t>(totalSpanCount);
    volume.spans.clear();
    volume.spans.reserve(totalSpanCount);
    for (std::size_t chunkIndex = 0U; chunkIndex < arena.activeChunkCount; ++chunkIndex) {
        const auto& chunk = arena.chunkElements[chunkIndex];
        volume.spans.insert(volume.spans.end(), chunk.begin(), chunk.end());
    }
}

inline void reduceColumnBoundaryFluxes(std::span<const StratifiedVolumeBoundaryFluxes> columnFluxes,
                                       StratifiedVolumeBoundaryFluxes& boundaryFluxesInOut) noexcept {
    world::CompensatedSum rechargeFluidSum{};
    world::CompensatedSum seepageFluidSum{};
    world::CompensatedSum evaporatedFluidSum{};
    world::CompensatedSum weatheredSolidSum{};
    world::CompensatedSum weatheredFluidSum{};
    std::array<world::CompensatedSum, maximumReactiveSoluteSpeciesCount> rechargeSoluteSums{};
    std::array<world::CompensatedSum, maximumReactiveSoluteSpeciesCount> seepageSoluteSums{};
    std::array<world::CompensatedSum, maximumReactiveSoluteSpeciesCount> weatheredSoluteSums{};

    for (const StratifiedVolumeBoundaryFluxes& localFlux : columnFluxes) {
        world::accumulate(rechargeFluidSum, localFlux.rechargeInflowCarrierFluidMassKilograms);
        world::accumulate(seepageFluidSum, localFlux.seepageOutflowCarrierFluidMassKilograms);
        world::accumulate(evaporatedFluidSum, localFlux.evaporatedCarrierFluidMassKilograms);
        world::accumulate(weatheredSolidSum, localFlux.weatheredExportSolidMassKilograms);
        world::accumulate(weatheredFluidSum, localFlux.weatheredExportCarrierFluidMassKilograms);
        for (std::size_t speciesIndex = 0U; speciesIndex < maximumReactiveSoluteSpeciesCount; ++speciesIndex) {
            world::accumulate(rechargeSoluteSums[speciesIndex],
                              localFlux.rechargeInflowSoluteMassKilograms[speciesIndex]);
            world::accumulate(seepageSoluteSums[speciesIndex],
                              localFlux.seepageOutflowSoluteMassKilograms[speciesIndex]);
            world::accumulate(weatheredSoluteSums[speciesIndex],
                              localFlux.weatheredExportSoluteMassKilograms[speciesIndex]);
        }
    }
    boundaryFluxesInOut.rechargeInflowCarrierFluidMassKilograms += world::combined(rechargeFluidSum);
    boundaryFluxesInOut.seepageOutflowCarrierFluidMassKilograms += world::combined(seepageFluidSum);
    boundaryFluxesInOut.evaporatedCarrierFluidMassKilograms += world::combined(evaporatedFluidSum);
    boundaryFluxesInOut.weatheredExportSolidMassKilograms += world::combined(weatheredSolidSum);
    boundaryFluxesInOut.weatheredExportCarrierFluidMassKilograms += world::combined(weatheredFluidSum);
    for (std::size_t speciesIndex = 0U; speciesIndex < maximumReactiveSoluteSpeciesCount; ++speciesIndex) {
        boundaryFluxesInOut.rechargeInflowSoluteMassKilograms[speciesIndex] +=
            world::combined(rechargeSoluteSums[speciesIndex]);
        boundaryFluxesInOut.seepageOutflowSoluteMassKilograms[speciesIndex] +=
            world::combined(seepageSoluteSums[speciesIndex]);
        boundaryFluxesInOut.weatheredExportSoluteMassKilograms[speciesIndex] +=
            world::combined(weatheredSoluteSums[speciesIndex]);
    }
}

[[nodiscard]] inline bool isUnconsolidatedTalusSpan(const StratifiedColumnSpan& span) noexcept {
    return static_cast<double>(span.cementationFraction) <= 1.0e-9 &&
           static_cast<double>(span.brittleDamageFraction) >= 1.0 - 1.0e-6;
}

inline void mergeIncomingPoreFluidIntoSpan(
    StratifiedColumnSpan& targetSpan, std::uint32_t incomingCarrierFluidRowIndex, double incomingFluidMassPerArea,
    const std::array<double, maximumReactiveSoluteSpeciesCount>& incomingSoluteMassPerArea,
    const StratifiedContinuumMaterialCatalog& catalog, double& drainedFluidPerAreaInOut,
    std::array<double, maximumReactiveSoluteSpeciesCount>& drainedSolutePerAreaInOut) noexcept {
    const double boundedIncomingFluidMass = std::max(0.0, incomingFluidMassPerArea);
    const CarrierFluidPropertyRow& targetFluidRow =
        resolveCarrierFluidRow(catalog, targetSpan.carrierFluidPropertyRowIndex);
    const double targetFluidVolumeDepth = std::max(0.0, targetSpan.poreFluid.carrierFluidMassKilogramsPerSquareMeter) /
                                          std::max(targetFluidRow.fluidDensityKilogramsPerCubicMeter, 1.0);
    const CarrierFluidPropertyRow& incomingFluidRow = resolveCarrierFluidRow(catalog, incomingCarrierFluidRowIndex);
    const double incomingFluidVolumeDepth =
        boundedIncomingFluidMass / std::max(incomingFluidRow.fluidDensityKilogramsPerCubicMeter, 1.0);

    const bool targetIsDry = targetFluidVolumeDepth <= minimumFluidVolumeDepthMeters;
    const bool incomingHasFluid = incomingFluidVolumeDepth > minimumFluidVolumeDepthMeters;
    const bool distinctFluidRows = targetSpan.carrierFluidPropertyRowIndex != incomingCarrierFluidRowIndex;

    if (incomingHasFluid && targetIsDry) {
        if (distinctFluidRows && targetSpan.poreFluid.carrierFluidMassKilogramsPerSquareMeter > 0.0) {
            drainedFluidPerAreaInOut += targetSpan.poreFluid.carrierFluidMassKilogramsPerSquareMeter;
            targetSpan.poreFluid.carrierFluidMassKilogramsPerSquareMeter = 0.0;
            for (std::size_t speciesIndex = 0U; speciesIndex < maximumReactiveSoluteSpeciesCount; ++speciesIndex) {
                drainedSolutePerAreaInOut[speciesIndex] +=
                    targetSpan.poreFluid.dissolvedSoluteMassKilogramsPerSquareMeter[speciesIndex];
                targetSpan.poreFluid.dissolvedSoluteMassKilogramsPerSquareMeter[speciesIndex] = 0.0;
            }
        }
        targetSpan.carrierFluidPropertyRowIndex = incomingCarrierFluidRowIndex;
    } else if (incomingHasFluid && !targetIsDry && distinctFluidRows) {
        drainedFluidPerAreaInOut += boundedIncomingFluidMass;
        for (std::size_t speciesIndex = 0U; speciesIndex < maximumReactiveSoluteSpeciesCount; ++speciesIndex) {
            drainedSolutePerAreaInOut[speciesIndex] += std::max(0.0, incomingSoluteMassPerArea[speciesIndex]);
        }
        return;
    }

    targetSpan.poreFluid.carrierFluidMassKilogramsPerSquareMeter += boundedIncomingFluidMass;
    for (std::size_t speciesIndex = 0U; speciesIndex < maximumReactiveSoluteSpeciesCount; ++speciesIndex) {
        targetSpan.poreFluid.dissolvedSoluteMassKilogramsPerSquareMeter[speciesIndex] +=
            std::max(0.0, incomingSoluteMassPerArea[speciesIndex]);
    }
}

inline void expelExcessFluidFromReducedPoreSpace(
    StratifiedColumnSpan& span, const StratifiedContinuumMaterialCatalog& catalog, double thicknessMeters,
    double& expelledFluidMassPerAreaInOut,
    std::array<double, maximumReactiveSoluteSpeciesCount>& expelledSoluteMassPerAreaInOut) noexcept {
    const CarrierFluidPropertyRow& fluidRow = resolveCarrierFluidRow(catalog, span.carrierFluidPropertyRowIndex);
    const double fluidDensity = std::max(fluidRow.fluidDensityKilogramsPerCubicMeter, 1.0);
    const double maximumFluidMass =
        std::max(0.0, static_cast<double>(span.porosityFraction) * thicknessMeters * fluidDensity);
    const double currentFluidMass = span.poreFluid.carrierFluidMassKilogramsPerSquareMeter;
    if (currentFluidMass <= maximumFluidMass) {
        return;
    }
    const double excessFluidMass = currentFluidMass - maximumFluidMass;
    const double expelledFraction = std::clamp(excessFluidMass / currentFluidMass, 0.0, 1.0);
    span.poreFluid.carrierFluidMassKilogramsPerSquareMeter = maximumFluidMass;
    expelledFluidMassPerAreaInOut += excessFluidMass;
    for (std::size_t speciesIndex = 0U; speciesIndex < maximumReactiveSoluteSpeciesCount; ++speciesIndex) {
        const double expelledSolute =
            span.poreFluid.dissolvedSoluteMassKilogramsPerSquareMeter[speciesIndex] * expelledFraction;
        span.poreFluid.dissolvedSoluteMassKilogramsPerSquareMeter[speciesIndex] -= expelledSolute;
        expelledSoluteMassPerAreaInOut[speciesIndex] += expelledSolute;
    }
}

} // namespace derivean::engine::stratifiedContinuum::detail
