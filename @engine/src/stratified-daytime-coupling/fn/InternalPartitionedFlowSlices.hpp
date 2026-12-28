#pragma once

#include "matter/fn/MaterialTotals.hpp"
#include "stratified-continuum/constant/StratifiedContinuumConstants.hpp"
#include "stratified-continuum/schema/StratifiedMatterVolume.hpp"
#include "stratified-continuum/schema/StratifiedTileDirtyBounds.hpp"
#include "stratified-daytime-coupling/constant/StratifiedDaytimeCouplingConstants.hpp"
#include "stratified-daytime-coupling/fn/InternalMultiTileSurfaceFlowPartition.hpp"
#include "stratified-daytime-coupling/schema/StratifiedDirtyRegionMask.hpp"
#include "surface-flow-patch/schema/LocalSurfaceFlowPatch.hpp"
#include "surface-flow/constant/SurfaceFlowConstants.hpp"
#include "surface-flow/schema/SurfaceFlowState.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <vector>

namespace derivean::engine::stratifiedDaytimeCoupling::detail {

[[nodiscard]] inline bool quantizedBucketDiffers(double beforeValue, double afterValue) noexcept {
    constexpr double opticalQuantizationLevels = 256.0;
    return std::llround(std::clamp(beforeValue, 0.0, 1.0) * opticalQuantizationLevels) !=
           std::llround(std::clamp(afterValue, 0.0, 1.0) * opticalQuantizationLevels);
}

[[nodiscard]] inline bool spanHasVisualOrCollisionChange(
    const stratifiedContinuum::StratifiedColumnSpan& beforeSpan,
    const stratifiedContinuum::StratifiedColumnSpan& afterSpan) noexcept {
    constexpr double geometricInvalidationToleranceMeters = 1.0e-4;
    if (beforeSpan.materialPropertyRowIndex != afterSpan.materialPropertyRowIndex ||
        beforeSpan.poreFluid.carrierFluidPropertyRowIndex != afterSpan.poreFluid.carrierFluidPropertyRowIndex ||
        std::abs(beforeSpan.bottomElevationMeters - afterSpan.bottomElevationMeters) >
            geometricInvalidationToleranceMeters ||
        std::abs(beforeSpan.topElevationMeters - afterSpan.topElevationMeters) > geometricInvalidationToleranceMeters) {
        return true;
    }
    return quantizedBucketDiffers(beforeSpan.porosityFraction, afterSpan.porosityFraction) ||
           quantizedBucketDiffers(beforeSpan.cementationFraction, afterSpan.cementationFraction) ||
           quantizedBucketDiffers(beforeSpan.brittleDamageFraction, afterSpan.brittleDamageFraction) ||
           quantizedBucketDiffers(beforeSpan.poreFluid.saturationFraction, afterSpan.poreFluid.saturationFraction) ||
           quantizedBucketDiffers(beforeSpan.poreFluid.wetDarkeningReflectanceFactor,
                                  afterSpan.poreFluid.wetDarkeningReflectanceFactor);
}

// Extracts tight 3D dirty bounds for volumetric brick & Jolt collision invalidation using drift-free 1/256 optical
// quantization buckets so sub-threshold micro-drizzle conserves mass without triggering full-tile brick rebuild storms.
[[nodiscard]] inline stratifiedContinuum::StratifiedTileDirtyBounds buildVisualAndCollisionDirtyBounds(
    const stratifiedContinuum::StratifiedMatterVolume& volumeBefore,
    const stratifiedContinuum::StratifiedMatterVolume& volumeAfter,
    const StratifiedDirtyRegionMask& dirtyMask) noexcept {
    stratifiedContinuum::StratifiedTileDirtyBounds bounds{.hasVisualOrCollisionChange = false};
    if (!dirtyMask.hasAnyDirtyRegion || volumeBefore.columnCountEast != volumeAfter.columnCountEast ||
        volumeBefore.columnCountNorth != volumeAfter.columnCountNorth) {
        return bounds;
    }
    double minimumEast = std::numeric_limits<double>::infinity();
    double maximumEast = -std::numeric_limits<double>::infinity();
    double minimumNorth = std::numeric_limits<double>::infinity();
    double maximumNorth = -std::numeric_limits<double>::infinity();
    double minimumElevation = std::numeric_limits<double>::infinity();
    double maximumElevation = -std::numeric_limits<double>::infinity();
    const double spacing = std::max(volumeAfter.columnSpacingMeters, minimumCoupledCellSpacingMeters);

    const std::size_t columnCount = dirtyMask.dirtyColumnFlags.size();
    for (std::size_t columnIndex = 0U; columnIndex < columnCount; ++columnIndex) {
        if (dirtyMask.dirtyColumnFlags[columnIndex] == 0U) {
            continue;
        }
        const std::size_t beforeBegin = volumeBefore.columnSpanOffsets[columnIndex];
        const std::size_t beforeEnd = volumeBefore.columnSpanOffsets[columnIndex + 1U];
        const std::size_t afterBegin = volumeAfter.columnSpanOffsets[columnIndex];
        const std::size_t afterEnd = volumeAfter.columnSpanOffsets[columnIndex + 1U];
        bool visualDirty = (beforeEnd - beforeBegin) != (afterEnd - afterBegin);
        if (!visualDirty) {
            for (std::size_t offset = 0U; offset < (afterEnd - afterBegin); ++offset) {
                if (spanHasVisualOrCollisionChange(volumeBefore.spans[beforeBegin + offset],
                                                   volumeAfter.spans[afterBegin + offset])) {
                    visualDirty = true;
                    break;
                }
            }
        }
        if (!visualDirty) {
            continue;
        }
        bounds.hasVisualOrCollisionChange = true;
        const auto eastIndex = static_cast<std::uint32_t>(columnIndex % volumeAfter.columnCountEast);
        const auto northIndex = static_cast<std::uint32_t>(columnIndex / volumeAfter.columnCountEast);
        const double columnMinimumEast = volumeAfter.originEastMeters + static_cast<double>(eastIndex) * spacing;
        const double columnMinimumNorth = volumeAfter.originNorthMeters + static_cast<double>(northIndex) * spacing;
        minimumEast = std::min(minimumEast, columnMinimumEast);
        maximumEast = std::max(maximumEast, columnMinimumEast + spacing);
        minimumNorth = std::min(minimumNorth, columnMinimumNorth);
        maximumNorth = std::max(maximumNorth, columnMinimumNorth + spacing);
        minimumElevation = std::min(minimumElevation, dirtyMask.dirtyColumnMinimumElevationMeters[columnIndex]);
        maximumElevation = std::max(maximumElevation, dirtyMask.dirtyColumnMaximumElevationMeters[columnIndex]);
    }
    if (bounds.hasVisualOrCollisionChange) {
        bounds.minimumEastMeters = minimumEast;
        bounds.maximumEastMeters = maximumEast;
        bounds.minimumNorthMeters = minimumNorth;
        bounds.maximumNorthMeters = maximumNorth;
        bounds.minimumElevationMeters = minimumElevation;
        bounds.maximumElevationMeters = maximumElevation;
    }
    return bounds;
}

inline void preparePartitionedFlowSlice(
    const surfaceFlowPatch::LocalSurfaceFlowPatch& patch,
    const std::vector<std::array<double, stratifiedContinuum::maximumReactiveSoluteSpeciesCount>>& fullSolutes,
    const std::vector<double>& cellShares, simulation::surfaceFlow::SurfaceFlowState& sliceStateOut,
    std::vector<std::array<double, stratifiedContinuum::maximumReactiveSoluteSpeciesCount>>& sliceSolutesOut) {
    sliceStateOut = patch.state;
    const std::size_t cellCount = sliceStateOut.cells.size();
    sliceSolutesOut.assign(cellCount, std::array<double, stratifiedContinuum::maximumReactiveSoluteSpeciesCount>{});
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double share = std::clamp(cellShares[cellIndex], 0.0, 1.0);
        sliceStateOut.cells[cellIndex].mobileDepthMeters =
            std::max(0.0, sliceStateOut.cells[cellIndex].mobileDepthMeters) * share;
        for (std::size_t speciesIndex = 0U; speciesIndex < stratifiedContinuum::maximumReactiveSoluteSpeciesCount;
             ++speciesIndex) {
            sliceSolutesOut[cellIndex][speciesIndex] = std::max(0.0, fullSolutes[cellIndex][speciesIndex]) * share;
        }
    }
}

inline void recombinePartitionedSurfaceFlowSlices(
    surfaceFlowPatch::LocalSurfaceFlowPatch& patch,
    std::vector<std::array<double, stratifiedContinuum::maximumReactiveSoluteSpeciesCount>>& fullSolutes,
    const MultiTileSurfaceFlowPartition& partition,
    const std::vector<simulation::surfaceFlow::SurfaceFlowState>& sliceStates,
    const std::vector<std::vector<std::array<double, stratifiedContinuum::maximumReactiveSoluteSpeciesCount>>>&
        sliceSolutes,
    const std::vector<std::uint8_t>& cellHadDirtySpan, bool& bedElevationModifiedOut) {
    const std::size_t cellCount = patch.state.cells.size();
    const std::size_t tileCount = sliceStates.size();
    std::uint32_t wetCellCount = 0U;

    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        auto& cell = patch.state.cells[cellIndex];
        if (partition.cellCoveredByAnyTile[cellIndex] != 0U) {
            const double cellAreaSquareMeters = std::max(patch.sharedGraph->cellAreasSquareMeters[cellIndex], 1.0e-12);
            world::CompensatedSum totalVolumeSum{};
            world::CompensatedSum totalMassSum{};
            world::CompensatedSum totalThermalMassSum{};
            world::CompensatedSum blendedBedElevationSum{};
            std::array<world::CompensatedSum, stratifiedContinuum::maximumReactiveSoluteSpeciesCount>
                totalSolutePerAreaSums{};

            for (std::size_t tileIndex = 0U; tileIndex < tileCount; ++tileIndex) {
                const double share = partition.flowCellShareByTile[tileIndex][cellIndex];
                if (!(share > 0.0)) {
                    continue;
                }
                const auto& sliceCell = sliceStates[tileIndex].cells[cellIndex];
                const double sliceVolume = std::max(0.0, sliceCell.mobileDepthMeters) * cellAreaSquareMeters;
                const double sliceDensity = std::max(sliceCell.densityKilogramsPerCubicMeter, 1.0);
                const double sliceMass = sliceVolume * sliceDensity;
                world::accumulate(totalVolumeSum, sliceVolume);
                world::accumulate(totalMassSum, sliceMass);
                world::accumulate(totalThermalMassSum, sliceMass * sliceCell.temperatureKelvin);
                world::accumulate(blendedBedElevationSum, share * sliceCell.bedElevationMeters);
                for (std::size_t speciesIndex = 0U;
                     speciesIndex < stratifiedContinuum::maximumReactiveSoluteSpeciesCount; ++speciesIndex) {
                    world::accumulate(totalSolutePerAreaSums[speciesIndex],
                                      std::max(0.0, sliceSolutes[tileIndex][cellIndex][speciesIndex]));
                }
            }

            const double totalVolume = world::combined(totalVolumeSum);
            const double totalMass = world::combined(totalMassSum);
            if (totalVolume > 0.0 && totalMass > 0.0) {
                cell.mobileDepthMeters = totalVolume / cellAreaSquareMeters;
                cell.densityKilogramsPerCubicMeter = totalMass / totalVolume;
                cell.temperatureKelvin = std::max(world::combined(totalThermalMassSum) / totalMass,
                                                  stratifiedContinuum::minimumTemperatureKelvin);
                const double meltingWidth = cell.liquidusTemperatureKelvin - cell.solidusTemperatureKelvin;
                cell.liquidMassFraction =
                    meltingWidth > 1.0e-6
                        ? std::clamp((cell.temperatureKelvin - cell.solidusTemperatureKelvin) / meltingWidth, 0.0, 1.0)
                        : ((cell.temperatureKelvin >= cell.solidusTemperatureKelvin) ? 1.0 : 0.0);
            } else {
                cell.mobileDepthMeters = 0.0;
            }
            for (std::size_t speciesIndex = 0U; speciesIndex < stratifiedContinuum::maximumReactiveSoluteSpeciesCount;
                 ++speciesIndex) {
                fullSolutes[cellIndex][speciesIndex] = world::combined(totalSolutePerAreaSums[speciesIndex]);
            }
            if (cellHadDirtySpan[cellIndex] != 0U) {
                const double blendedBedElevation = world::combined(blendedBedElevationSum);
                if (std::isfinite(blendedBedElevation) &&
                    std::abs(blendedBedElevation - cell.bedElevationMeters) > minimumCoupledBedElevationChangeMeters) {
                    cell.bedElevationMeters = blendedBedElevation;
                    bedElevationModifiedOut = true;
                }
            }
            if (cellIndex < patch.cellSkinTemperaturesKelvin.size()) {
                patch.cellSkinTemperaturesKelvin[cellIndex] = cell.temperatureKelvin;
            }
        }
        if (cell.mobileDepthMeters > simulation::surfaceFlow::defaultWettingThresholdMeters) {
            ++wetCellCount;
        }
    }
    patch.wetCellCount = wetCellCount;
    patch.hasActiveMobileFlow = (wetCellCount > 0U);
}

} // namespace derivean::engine::stratifiedDaytimeCoupling::detail
