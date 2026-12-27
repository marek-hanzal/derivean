#include "surface-volumetric-terrain/fn/PlanVolumetricTerrainBricks.hpp"

#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "surface-volumetric-terrain/fn/SampleVolumetricTerrainColumn.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <limits>

namespace derivean::engine::surfaceVolumetricTerrain {
namespace {

[[nodiscard]] double computeHorizontalBoxDistanceMeters(glm::dvec2 observerChartMeters, double minimumEastMeters,
                                                        double maximumEastMeters, double minimumSouthMeters,
                                                        double maximumSouthMeters) noexcept {
    const double deltaEast =
        std::max({minimumEastMeters - observerChartMeters.x, 0.0, observerChartMeters.x - maximumEastMeters});
    const double deltaSouth =
        std::max({minimumSouthMeters - observerChartMeters.y, 0.0, observerChartMeters.y - maximumSouthMeters});
    return std::hypot(deltaEast, deltaSouth);
}

[[nodiscard]] double computeThreeDimensionalBrickDistanceMeters(const VolumetricTerrainBrickKey& key,
                                                                glm::dvec3 pointChartMeters) noexcept {
    const double edge = static_cast<double>(key.brickEdgeMeters);
    const double minimumEast = static_cast<double>(key.originEastMeters);
    const double minimumElevation = static_cast<double>(key.originElevationMeters);
    const double minimumSouth = static_cast<double>(key.originSouthMeters);
    const double deltaEast =
        std::max({minimumEast - pointChartMeters.x, 0.0, pointChartMeters.x - (minimumEast + edge)});
    const double deltaElevation =
        std::max({minimumElevation - pointChartMeters.y, 0.0, pointChartMeters.y - (minimumElevation + edge)});
    const double deltaSouth =
        std::max({minimumSouth - pointChartMeters.z, 0.0, pointChartMeters.z - (minimumSouth + edge)});
    return std::sqrt(deltaEast * deltaEast + deltaElevation * deltaElevation + deltaSouth * deltaSouth);
}

} // namespace

std::vector<VolumetricTerrainBrickKey> planVolumetricTerrainBricksFromColumnGrid(
    const VolumetricTerrainColumnGrid& columnGrid, std::uint8_t coarseEdgesMask) {
    std::vector<VolumetricTerrainBrickKey> brickKeys;
    const VolumetricTerrainElevationRange range = computeActiveVolumetricBrickElevationRange(columnGrid);
    if (!range.hasActiveBricks) {
        return brickKeys;
    }
    brickKeys.reserve(range.activeBrickCount);
    const auto edgeSigned = static_cast<std::int32_t>(columnGrid.brickEdgeMeters);
    for (std::uint32_t slabOffset = 0U; slabOffset < range.activeBrickCount; ++slabOffset) {
        brickKeys.push_back(VolumetricTerrainBrickKey{
            .originEastMeters = columnGrid.originEastMeters,
            .originElevationMeters =
                range.minimumBrickOriginElevationMeters + static_cast<std::int32_t>(slabOffset) * edgeSigned,
            .originSouthMeters = columnGrid.originSouthMeters,
            .brickEdgeMeters = columnGrid.brickEdgeMeters,
            .coarseEdgesMask = coarseEdgesMask,
        });
    }
    return brickKeys;
}

std::vector<VolumetricTerrainBrickKey> planVolumetricTerrainBricks(
    const surfaceExplorer::SurfaceExplorer& explorer, const surfaceExplorer::PlanetarySurfaceRelief& planetary,
    double radiusMeters, const surfaceExplorer::SurfaceChunkStream& chunkStream, glm::dvec2 observerChartMeters) {
    std::vector<VolumetricTerrainBrickKey> brickKeys;
    if (!planetary.grid || !(radiusMeters > 0.0) || chunkStream.chunks.empty()) {
        return brickKeys;
    }

    brickKeys.reserve(chunkStream.chunks.size() * 2U);
    std::uint32_t triangleHint = surfaceExplorer::invalidDelaunayTriangleHint;

    for (const surfaceExplorer::SurfaceChunk& chunk : chunkStream.chunks) {
        if (chunk.edgeMeters < static_cast<int>(volumetricMinimumBrickEdgeMeters) ||
            chunk.edgeMeters > static_cast<int>(volumetricMaximumBrickEdgeMeters)) {
            continue;
        }
        const double minimumEast = static_cast<double>(chunk.westMeters);
        const double maximumEast = minimumEast + static_cast<double>(chunk.edgeMeters);
        const double minimumSouth = static_cast<double>(chunk.northMeters);
        const double maximumSouth = minimumSouth + static_cast<double>(chunk.edgeMeters);
        const double radialDistance = computeHorizontalBoxDistanceMeters(observerChartMeters, minimumEast, maximumEast,
                                                                         minimumSouth, maximumSouth);
        if (radialDistance >= volumetricTerrainCutoffRadiusMeters) {
            continue;
        }

        const double centerEast = 0.5 * (minimumEast + maximumEast);
        const double centerSouth = 0.5 * (minimumSouth + maximumSouth);
        const std::array<glm::dvec2, 5U> probePoints{{
            {minimumEast, minimumSouth},
            {maximumEast, minimumSouth},
            {minimumEast, maximumSouth},
            {maximumEast, maximumSouth},
            {centerEast, centerSouth},
        }};

        double minimumBedMeters = std::numeric_limits<double>::infinity();
        double maximumBedMeters = -std::numeric_limits<double>::infinity();
        double maximumSlopeObserved = 0.0;
        const double voxelSpacingMeters =
            static_cast<double>(chunk.edgeMeters) / static_cast<double>(volumetricBrickCellsPerSide);
        const double sculptingLevelOfDetailWeight =
            computeVolumetricLevelOfDetailSculptingWeight(static_cast<std::uint32_t>(chunk.edgeMeters));
        for (const glm::dvec2& probePoint : probePoints) {
            const VolumetricTerrainColumnContext sample =
                sampleVolumetricTerrainColumn(explorer, planetary, radiusMeters, probePoint, triangleHint,
                                              voxelSpacingMeters, sculptingLevelOfDetailWeight);
            minimumBedMeters = std::min(minimumBedMeters, sample.solidBedElevationMeters);
            maximumBedMeters = std::max(maximumBedMeters, sample.solidBedElevationMeters);
            maximumSlopeObserved = std::max(maximumSlopeObserved, sample.macroSlopeMagnitude);
        }
        if (!std::isfinite(minimumBedMeters) || !std::isfinite(maximumBedMeters)) {
            continue;
        }

        // Pad conservatively for steep slopes and interior curvature between the 5 probe points so active bricks are
        // never missed while O(1) vertical slab culling still discards empty air and deep solid slabs.
        const double interiorReliefPadMeters =
            0.12 * static_cast<double>(chunk.edgeMeters) * std::min(maximumSlopeObserved, 1.5);
        const double minimumEnvelopeMeters =
            minimumBedMeters - volumetricMaximumUndercutMarginMeters - interiorReliefPadMeters;
        const double maximumEnvelopeMeters =
            maximumBedMeters + volumetricMaximumOverhangAndSnowMarginMeters + interiorReliefPadMeters;

        const double edgeDouble = static_cast<double>(chunk.edgeMeters);
        const auto minimumSlab = static_cast<std::int64_t>(std::floor(minimumEnvelopeMeters / edgeDouble));
        const auto maximumSlab = static_cast<std::int64_t>(std::floor(maximumEnvelopeMeters / edgeDouble));
        for (std::int64_t slabIndex = minimumSlab; slabIndex <= maximumSlab; ++slabIndex) {
            brickKeys.push_back(VolumetricTerrainBrickKey{
                .originEastMeters = chunk.westMeters,
                .originElevationMeters = static_cast<std::int32_t>(slabIndex * chunk.edgeMeters),
                .originSouthMeters = chunk.northMeters,
                .brickEdgeMeters = static_cast<std::uint32_t>(chunk.edgeMeters),
                .coarseEdgesMask = chunk.coarseEdges,
            });
        }
    }

    std::sort(brickKeys.begin(), brickKeys.end());
    brickKeys.erase(std::unique(brickKeys.begin(), brickKeys.end()), brickKeys.end());
    return brickKeys;
}

std::vector<VolumetricTerrainBrickKey> selectVolumetricCollisionBricks(
    std::span<const VolumetricTerrainBrickKey> plannedBricks, glm::dvec3 playerChartMeters,
    double selectionRadiusMeters) {
    std::vector<VolumetricTerrainBrickKey> collisionBricks;
    if (plannedBricks.empty() || !(selectionRadiusMeters > 0.0)) {
        return collisionBricks;
    }
    for (const VolumetricTerrainBrickKey& key : plannedBricks) {
        if (key.brickEdgeMeters > volumetricMaximumCollisionBrickEdgeMeters) {
            continue;
        }
        if (computeThreeDimensionalBrickDistanceMeters(key, playerChartMeters) <= selectionRadiusMeters) {
            collisionBricks.push_back(key);
        }
    }
    return collisionBricks;
}

} // namespace derivean::engine::surfaceVolumetricTerrain
