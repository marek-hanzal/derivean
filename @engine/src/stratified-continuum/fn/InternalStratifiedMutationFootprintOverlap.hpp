#pragma once

#include "stratified-continuum/schema/StratifiedMatterVolumeTile.hpp"
#include "stratified-continuum/schema/StratifiedTileDirtyBounds.hpp"
#include "stratified-continuum/schema/StratifiedTileMutationFootprint.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <glm/geometric.hpp>
#include <glm/vec2.hpp>
#include <glm/vec3.hpp>
#include <limits>

namespace derivean::engine::stratifiedContinuum {

inline constexpr std::size_t stratifiedMutationFootprintHistoryCapacity = 64U;

[[nodiscard]] inline StratifiedTileMutationFootprint buildStratifiedTileMutationFootprint(
    const StratifiedMatterVolumeTile& tile, const StratifiedTileDirtyBounds& dirtyBounds,
    std::uint64_t mutationRevision) noexcept {
    const double paddingMeters = std::max(2.0 * tile.volume.columnSpacingMeters, 2.0);
    return StratifiedTileMutationFootprint{
        .mutationRevision = mutationRevision,
        .centerDirectionUnit = tile.centerDirectionUnit,
        .eastAxisUnit = tile.eastAxisUnit,
        .northAxisUnit = tile.northAxisUnit,
        .planetRadiusMeters = tile.planetRadiusMeters,
        .tileOriginEastMeters = tile.volume.originEastMeters,
        .tileOriginNorthMeters = tile.volume.originNorthMeters,
        .tileHalfExtentEastMeters = tile.halfExtentEastMeters,
        .tileHalfExtentNorthMeters = tile.halfExtentNorthMeters,
        .minimumEastMeters = dirtyBounds.minimumEastMeters,
        .maximumEastMeters = dirtyBounds.maximumEastMeters,
        .minimumNorthMeters = dirtyBounds.minimumNorthMeters,
        .maximumNorthMeters = dirtyBounds.maximumNorthMeters,
        .minimumElevationMeters = dirtyBounds.minimumElevationMeters,
        .maximumElevationMeters = dirtyBounds.maximumElevationMeters,
        .paddingMeters = paddingMeters,
    };
}

[[nodiscard]] inline StratifiedTileMutationFootprint buildFullStratifiedTileMutationFootprint(
    const StratifiedMatterVolumeTile& tile, std::uint64_t mutationRevision) noexcept {
    const double minimumElevationMeters =
        std::isfinite(tile.minimumElevationMeters) ? tile.minimumElevationMeters : -1.0e9;
    const double maximumElevationMeters =
        std::isfinite(tile.maximumElevationMeters) ? tile.maximumElevationMeters : 1.0e9;
    const StratifiedTileDirtyBounds fullTileBounds{
        .hasVisualOrCollisionChange = true,
        .fullTileDirty = true,
        .minimumEastMeters = tile.volume.originEastMeters,
        .maximumEastMeters = tile.volume.originEastMeters + 2.0 * tile.halfExtentEastMeters,
        .minimumNorthMeters = tile.volume.originNorthMeters,
        .maximumNorthMeters = tile.volume.originNorthMeters + 2.0 * tile.halfExtentNorthMeters,
        .minimumElevationMeters = minimumElevationMeters,
        .maximumElevationMeters = maximumElevationMeters,
    };
    return buildStratifiedTileMutationFootprint(tile, fullTileBounds, mutationRevision);
}

[[nodiscard]] inline bool doesChartBoxOverlapMutationFootprint(
    const StratifiedTileMutationFootprint& footprint, const glm::dvec3& chartEast, const glm::dvec3& chartUp,
    const glm::dvec3& chartSouth, double radiusMeters, glm::dvec2 minimumChartMeters, glm::dvec2 maximumChartMeters,
    double minimumElevationMeters, double maximumElevationMeters) noexcept {
    if (!(radiusMeters > 0.0) || !(footprint.planetRadiusMeters > 0.0)) {
        return true;
    }
    const double padding = std::max(footprint.paddingMeters, 0.0);
    if (maximumElevationMeters < footprint.minimumElevationMeters - padding ||
        minimumElevationMeters > footprint.maximumElevationMeters + padding) {
        return false;
    }

    const std::array<glm::dvec2, 5U> chartPointsMeters{{
        {minimumChartMeters.x, minimumChartMeters.y},
        {maximumChartMeters.x, minimumChartMeters.y},
        {minimumChartMeters.x, maximumChartMeters.y},
        {maximumChartMeters.x, maximumChartMeters.y},
        0.5 * (minimumChartMeters + maximumChartMeters),
    }};
    double minimumProjectedEast = std::numeric_limits<double>::infinity();
    double maximumProjectedEast = -std::numeric_limits<double>::infinity();
    double minimumProjectedNorth = std::numeric_limits<double>::infinity();
    double maximumProjectedNorth = -std::numeric_limits<double>::infinity();

    for (const glm::dvec2& chartPoint : chartPointsMeters) {
        const glm::dvec3 directionUnit = glm::normalize(chartEast * (chartPoint.x / radiusMeters) + chartUp +
                                                        chartSouth * (chartPoint.y / radiusMeters));
        const double alignment = glm::dot(directionUnit, footprint.centerDirectionUnit);
        if (!(alignment > 0.5)) {
            return false;
        }
        const double scaleMeters = footprint.planetRadiusMeters / alignment;
        const double localEastMeters = footprint.tileOriginEastMeters + footprint.tileHalfExtentEastMeters +
                                       scaleMeters * glm::dot(directionUnit, footprint.eastAxisUnit);
        const double localNorthMeters = footprint.tileOriginNorthMeters + footprint.tileHalfExtentNorthMeters +
                                        scaleMeters * glm::dot(directionUnit, footprint.northAxisUnit);
        minimumProjectedEast = std::min(minimumProjectedEast, localEastMeters);
        maximumProjectedEast = std::max(maximumProjectedEast, localEastMeters);
        minimumProjectedNorth = std::min(minimumProjectedNorth, localNorthMeters);
        maximumProjectedNorth = std::max(maximumProjectedNorth, localNorthMeters);
    }

    const bool overlapsEast = maximumProjectedEast >= footprint.minimumEastMeters - padding &&
                              minimumProjectedEast <= footprint.maximumEastMeters + padding;
    const bool overlapsNorth = maximumProjectedNorth >= footprint.minimumNorthMeters - padding &&
                               minimumProjectedNorth <= footprint.maximumNorthMeters + padding;
    return overlapsEast && overlapsNorth;
}

// Bounded ring buffer recording recent localized dirty tile mutation footprints for selective brick invalidation.
struct StratifiedMutationFootprintHistory {
    std::array<StratifiedTileMutationFootprint, stratifiedMutationFootprintHistoryCapacity> footprints{};
    std::size_t entryCount = 0U;
    std::size_t writeIndex = 0U;
    std::uint64_t fullInvalidationRevision = 0U;
    std::uint64_t earliestTrackedRevision = 0U;

    void recordFullInvalidation(std::uint64_t newRevision) noexcept {
        fullInvalidationRevision = newRevision;
        entryCount = 0U;
        writeIndex = 0U;
        earliestTrackedRevision = 0U;
    }

    void recordLocalizedFootprint(const StratifiedTileMutationFootprint& footprint) noexcept {
        if (entryCount == 0U) {
            earliestTrackedRevision = footprint.mutationRevision;
        } else if (entryCount == stratifiedMutationFootprintHistoryCapacity) {
            const std::uint64_t evictedRevision = footprints[writeIndex].mutationRevision;
            const std::size_t nextOldestIndex = (writeIndex + 1U) % stratifiedMutationFootprintHistoryCapacity;
            earliestTrackedRevision = std::max(earliestTrackedRevision,
                                               std::max(evictedRevision + 1U, footprints[nextOldestIndex].mutationRevision));
        }
        footprints[writeIndex] = footprint;
        writeIndex = (writeIndex + 1U) % stratifiedMutationFootprintHistoryCapacity;
        if (entryCount < stratifiedMutationFootprintHistoryCapacity) {
            ++entryCount;
        }
    }

    [[nodiscard]] bool overlapsSinceRevision(std::uint64_t previousRevision, std::uint64_t currentRevision,
                                             const glm::dvec3& chartEast, const glm::dvec3& chartUp,
                                             const glm::dvec3& chartSouth, double radiusMeters,
                                             glm::dvec2 minimumChartMeters, glm::dvec2 maximumChartMeters,
                                             double minimumElevationMeters,
                                             double maximumElevationMeters) const noexcept {
        if (previousRevision >= currentRevision) {
            return false;
        }
        if (previousRevision < fullInvalidationRevision || entryCount == 0U ||
            previousRevision + 1U < earliestTrackedRevision) {
            return true;
        }
        for (std::size_t index = 0U; index < entryCount; ++index) {
            const StratifiedTileMutationFootprint& footprint = footprints[index];
            if (footprint.mutationRevision <= previousRevision) {
                continue;
            }
            if (doesChartBoxOverlapMutationFootprint(footprint, chartEast, chartUp, chartSouth, radiusMeters,
                                                     minimumChartMeters, maximumChartMeters, minimumElevationMeters,
                                                     maximumElevationMeters)) {
                return true;
            }
        }
        return false;
    }
};

} // namespace derivean::engine::stratifiedContinuum
