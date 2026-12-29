#include "stratified-daytime-coupling/fn/StratifiedDirtyRegionTracker.hpp"

#include "stratified-continuum/fn/InternalStratifiedColumnHelpers.hpp"
#include "stratified-daytime-coupling/constant/StratifiedDaytimeCouplingConstants.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <vector>

namespace derivean::engine::stratifiedDaytimeCoupling {

namespace {

using namespace derivean::engine::stratifiedContinuum;

[[nodiscard]] bool spansDiffer(const StratifiedColumnSpan& beforeSpan, const StratifiedColumnSpan& afterSpan) noexcept {
    if (beforeSpan.materialPropertyRowIndex != afterSpan.materialPropertyRowIndex ||
        beforeSpan.carrierFluidPropertyRowIndex != afterSpan.carrierFluidPropertyRowIndex) {
        return true;
    }
    for (std::size_t constituentIndex = 0U; constituentIndex < solidConstituentEndMemberCount; ++constituentIndex) {
        if (std::abs(beforeSpan.constituentSolidMassFractions[constituentIndex] -
                     afterSpan.constituentSolidMassFractions[constituentIndex]) > dirtySpanComparisonTolerance) {
            return true;
        }
    }
    return std::abs(beforeSpan.bottomElevationMeters - afterSpan.bottomElevationMeters) >
               dirtySpanComparisonTolerance ||
           std::abs(beforeSpan.topElevationMeters - afterSpan.topElevationMeters) > dirtySpanComparisonTolerance ||
           std::abs(beforeSpan.solidMassKilogramsPerSquareMeter - afterSpan.solidMassKilogramsPerSquareMeter) >
               dirtySpanComparisonTolerance ||
           std::abs(static_cast<double>(beforeSpan.porosityFraction) -
                    static_cast<double>(afterSpan.porosityFraction)) > dirtySpanComparisonTolerance ||
           std::abs(static_cast<double>(beforeSpan.cementationFraction) -
                    static_cast<double>(afterSpan.cementationFraction)) > dirtySpanComparisonTolerance ||
           std::abs(static_cast<double>(beforeSpan.brittleDamageFraction) -
                    static_cast<double>(afterSpan.brittleDamageFraction)) > dirtySpanComparisonTolerance ||
           std::abs(static_cast<double>(beforeSpan.poreFluid.saturationFraction) -
                    static_cast<double>(afterSpan.poreFluid.saturationFraction)) > dirtySpanComparisonTolerance ||
           std::abs(static_cast<double>(beforeSpan.poreFluid.wetDarkeningReflectanceFactor) -
                    static_cast<double>(afterSpan.poreFluid.wetDarkeningReflectanceFactor)) >
               dirtySpanComparisonTolerance;
}

[[nodiscard]] std::int32_t floorDivideGridIndex(double coordinateMeters, double cellEdgeMeters) noexcept {
    return static_cast<std::int32_t>(std::floor(coordinateMeters / std::max(cellEdgeMeters, 1.0e-3)));
}

} // namespace

StratifiedDirtyRegionMask buildStratifiedDirtyRegionMask(const StratifiedMatterVolume& volumeBefore,
                                                         const StratifiedMatterVolume& volumeAfter,
                                                         std::uint32_t volumetricBrickEdgeMeters,
                                                         std::uint32_t collisionTileEdgeMeters,
                                                         core::WorkQueue* workQueue) {
    StratifiedDirtyRegionMask mask{};
    mask.columnCountEast = volumeAfter.columnCountEast;
    mask.columnCountNorth = volumeAfter.columnCountNorth;
    mask.columnSpacingMeters = volumeAfter.columnSpacingMeters;
    mask.originEastMeters = volumeAfter.originEastMeters;
    mask.originNorthMeters = volumeAfter.originNorthMeters;
    mask.volumetricBrickEdgeMeters = std::max<std::uint32_t>(volumetricBrickEdgeMeters, 1U);
    mask.collisionTileEdgeMeters = std::max<std::uint32_t>(collisionTileEdgeMeters, 1U);

    const std::size_t columnCount =
        static_cast<std::size_t>(mask.columnCountEast) * static_cast<std::size_t>(mask.columnCountNorth);
    if (columnCount == 0U) {
        return mask;
    }

    const bool dimensionsMatch = volumeBefore.columnCountEast == volumeAfter.columnCountEast &&
                                 volumeBefore.columnCountNorth == volumeAfter.columnCountNorth &&
                                 volumeBefore.columnSpanOffsets.size() == volumeAfter.columnSpanOffsets.size();

    mask.dirtyColumnFlags.assign(columnCount, 0U);
    mask.dirtyColumnMinimumElevationMeters.assign(columnCount, std::numeric_limits<double>::infinity());
    mask.dirtyColumnMaximumElevationMeters.assign(columnCount, -std::numeric_limits<double>::infinity());

    stratifiedContinuum::detail::runDeterministicIndexBatch(columnCount, workQueue, [&](std::size_t columnIndex) {
        const std::size_t afterBegin = volumeAfter.columnSpanOffsets[columnIndex];
        const std::size_t afterEnd = volumeAfter.columnSpanOffsets[columnIndex + 1U];
        const std::size_t beforeBegin = dimensionsMatch ? volumeBefore.columnSpanOffsets[columnIndex] : 0U;
        const std::size_t beforeEnd = dimensionsMatch ? volumeBefore.columnSpanOffsets[columnIndex + 1U] : 0U;
        const std::size_t afterCount = afterEnd - afterBegin;
        const std::size_t beforeCount = beforeEnd - beforeBegin;

        bool columnDirty = !dimensionsMatch || (afterCount != beforeCount);
        double minimumElevation = std::numeric_limits<double>::infinity();
        double maximumElevation = -std::numeric_limits<double>::infinity();

        if (!columnDirty) {
            for (std::size_t localIndex = 0U; localIndex < afterCount; ++localIndex) {
                const auto& beforeSpan = volumeBefore.spans[beforeBegin + localIndex];
                const auto& afterSpan = volumeAfter.spans[afterBegin + localIndex];
                if (spansDiffer(beforeSpan, afterSpan)) {
                    columnDirty = true;
                    minimumElevation =
                        std::min({minimumElevation, beforeSpan.bottomElevationMeters, afterSpan.bottomElevationMeters});
                    maximumElevation =
                        std::max({maximumElevation, beforeSpan.topElevationMeters, afterSpan.topElevationMeters});
                }
            }
        } else {
            for (std::size_t spanIndex = beforeBegin; spanIndex < beforeEnd; ++spanIndex) {
                minimumElevation = std::min(minimumElevation, volumeBefore.spans[spanIndex].bottomElevationMeters);
                maximumElevation = std::max(maximumElevation, volumeBefore.spans[spanIndex].topElevationMeters);
            }
            for (std::size_t spanIndex = afterBegin; spanIndex < afterEnd; ++spanIndex) {
                minimumElevation = std::min(minimumElevation, volumeAfter.spans[spanIndex].bottomElevationMeters);
                maximumElevation = std::max(maximumElevation, volumeAfter.spans[spanIndex].topElevationMeters);
            }
            if (!std::isfinite(minimumElevation) || !std::isfinite(maximumElevation)) {
                minimumElevation = volumeAfter.basalElevationMeters;
                maximumElevation = volumeAfter.basalElevationMeters;
            }
        }

        if (columnDirty) {
            mask.dirtyColumnFlags[columnIndex] = 1U;
            mask.dirtyColumnMinimumElevationMeters[columnIndex] = minimumElevation;
            mask.dirtyColumnMaximumElevationMeters[columnIndex] = maximumElevation;
        }
    });

    double minimumEast = std::numeric_limits<double>::infinity();
    double maximumEast = -std::numeric_limits<double>::infinity();
    double minimumNorth = std::numeric_limits<double>::infinity();
    double maximumNorth = -std::numeric_limits<double>::infinity();
    double minimumElevation = std::numeric_limits<double>::infinity();
    double maximumElevation = -std::numeric_limits<double>::infinity();

    const double spacing = std::max(mask.columnSpacingMeters, minimumCoupledCellSpacingMeters);
    const double brickEdge = static_cast<double>(mask.volumetricBrickEdgeMeters);
    const double collisionEdge = static_cast<double>(mask.collisionTileEdgeMeters);

    for (std::size_t columnIndex = 0U; columnIndex < columnCount; ++columnIndex) {
        if (mask.dirtyColumnFlags[columnIndex] == 0U) {
            continue;
        }
        ++mask.dirtyColumnCount;
        const auto eastIndex = static_cast<std::uint32_t>(columnIndex % mask.columnCountEast);
        const auto northIndex = static_cast<std::uint32_t>(columnIndex / mask.columnCountEast);
        const double columnMinimumEast = mask.originEastMeters + static_cast<double>(eastIndex) * spacing;
        const double columnMaximumEast = columnMinimumEast + spacing;
        const double columnMinimumNorth = mask.originNorthMeters + static_cast<double>(northIndex) * spacing;
        const double columnMaximumNorth = columnMinimumNorth + spacing;
        const double columnMinimumElevation = mask.dirtyColumnMinimumElevationMeters[columnIndex];
        const double columnMaximumElevation = mask.dirtyColumnMaximumElevationMeters[columnIndex];

        minimumEast = std::min(minimumEast, columnMinimumEast);
        maximumEast = std::max(maximumEast, columnMaximumEast);
        minimumNorth = std::min(minimumNorth, columnMinimumNorth);
        maximumNorth = std::max(maximumNorth, columnMaximumNorth);
        minimumElevation = std::min(minimumElevation, columnMinimumElevation);
        maximumElevation = std::max(maximumElevation, columnMaximumElevation);

        const std::int32_t brickMinimumEast = floorDivideGridIndex(columnMinimumEast, brickEdge);
        const std::int32_t brickMaximumEast =
            floorDivideGridIndex(std::nextafter(columnMaximumEast, columnMinimumEast), brickEdge);
        const std::int32_t brickMinimumNorth = floorDivideGridIndex(columnMinimumNorth, brickEdge);
        const std::int32_t brickMaximumNorth =
            floorDivideGridIndex(std::nextafter(columnMaximumNorth, columnMinimumNorth), brickEdge);
        const std::int32_t brickMinimumElevation = floorDivideGridIndex(columnMinimumElevation, brickEdge);
        const std::int32_t brickMaximumElevation = floorDivideGridIndex(
            std::max(columnMinimumElevation, std::nextafter(columnMaximumElevation, columnMinimumElevation)),
            brickEdge);
        for (std::int32_t brickNorth = brickMinimumNorth; brickNorth <= brickMaximumNorth; ++brickNorth) {
            for (std::int32_t brickElevation = brickMinimumElevation; brickElevation <= brickMaximumElevation;
                 ++brickElevation) {
                for (std::int32_t brickEast = brickMinimumEast; brickEast <= brickMaximumEast; ++brickEast) {
                    mask.dirtyVolumetricBricks.push_back(StratifiedDirtyBrickCoordinate{
                        .brickEastIndex = brickEast,
                        .brickElevationIndex = brickElevation,
                        .brickNorthIndex = brickNorth,
                    });
                }
            }
        }

        const std::int32_t tileMinimumEast = floorDivideGridIndex(columnMinimumEast, collisionEdge);
        const std::int32_t tileMaximumEast =
            floorDivideGridIndex(std::nextafter(columnMaximumEast, columnMinimumEast), collisionEdge);
        const std::int32_t tileMinimumNorth = floorDivideGridIndex(columnMinimumNorth, collisionEdge);
        const std::int32_t tileMaximumNorth =
            floorDivideGridIndex(std::nextafter(columnMaximumNorth, columnMinimumNorth), collisionEdge);
        for (std::int32_t tileNorth = tileMinimumNorth; tileNorth <= tileMaximumNorth; ++tileNorth) {
            for (std::int32_t tileEast = tileMinimumEast; tileEast <= tileMaximumEast; ++tileEast) {
                mask.dirtyCollisionTiles.push_back(StratifiedDirtyCollisionTileCoordinate{
                    .tileEastIndex = tileEast,
                    .tileNorthIndex = tileNorth,
                });
            }
        }
    }

    if (mask.dirtyColumnCount > 0U) {
        mask.hasAnyDirtyRegion = true;
        mask.dirtyColumnFraction = static_cast<double>(mask.dirtyColumnCount) / static_cast<double>(columnCount);
        mask.minimumEastMeters = minimumEast;
        mask.maximumEastMeters = maximumEast;
        mask.minimumNorthMeters = minimumNorth;
        mask.maximumNorthMeters = maximumNorth;
        mask.minimumElevationMeters = minimumElevation;
        mask.maximumElevationMeters = maximumElevation;

        std::sort(mask.dirtyVolumetricBricks.begin(), mask.dirtyVolumetricBricks.end());
        mask.dirtyVolumetricBricks.erase(
            std::unique(mask.dirtyVolumetricBricks.begin(), mask.dirtyVolumetricBricks.end()),
            mask.dirtyVolumetricBricks.end());
        std::sort(mask.dirtyCollisionTiles.begin(), mask.dirtyCollisionTiles.end());
        mask.dirtyCollisionTiles.erase(std::unique(mask.dirtyCollisionTiles.begin(), mask.dirtyCollisionTiles.end()),
                                       mask.dirtyCollisionTiles.end());
    }
    return mask;
}

} // namespace derivean::engine::stratifiedDaytimeCoupling
