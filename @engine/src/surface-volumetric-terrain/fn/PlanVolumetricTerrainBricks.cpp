// Cohesive owner (255 lines): quadtree volumetric brick planning, active envelope range checks, and collision brick
// selection.
#include "surface-volumetric-terrain/fn/PlanVolumetricTerrainBricks.hpp"

#include "stratified-continuum/fn/EnsureNearFieldStratifiedTiles.hpp"
#include "surface-chunk-stream/constant/SurfaceChunkResolution.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "surface-volumetric-terrain/fn/InternalVolumetricArchetypeEvaluation.hpp"
#include "surface-volumetric-terrain/fn/InternalVolumetricGeologicalStackGate.hpp"
#include "surface-volumetric-terrain/fn/InternalVolumetricLiveOverlayFootprints.hpp"
#include "surface-volumetric-terrain/fn/InternalVolumetricRegionalCoupling.hpp"
#include "surface-volumetric-terrain/fn/SampleVolumetricTerrainColumn.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <utility>

namespace derivean::engine::surfaceVolumetricTerrain {
namespace {

[[nodiscard]] double computeHorizontalBoxDistanceMeters(glm::dvec2 observerChartMeters, double minimumEastMeters,
                                                        double maximumEastMeters, double minimumSouthMeters,
                                                        double maximumSouthMeters) noexcept {
    return std::hypot(
        std::max({minimumEastMeters - observerChartMeters.x, 0.0, observerChartMeters.x - maximumEastMeters}),
        std::max({minimumSouthMeters - observerChartMeters.y, 0.0, observerChartMeters.y - maximumSouthMeters}));
}

[[nodiscard]] double computeThreeDimensionalBrickDistanceMeters(const VolumetricTerrainBrickKey& key,
                                                                glm::dvec3 pointChartMeters) noexcept {
    const double edge = static_cast<double>(key.brickEdgeMeters);
    const double deltaEast = std::max({static_cast<double>(key.originEastMeters) - pointChartMeters.x, 0.0,
                                       pointChartMeters.x - (static_cast<double>(key.originEastMeters) + edge)});
    const double deltaElevation =
        std::max({static_cast<double>(key.originElevationMeters) - pointChartMeters.y, 0.0,
                  pointChartMeters.y - (static_cast<double>(key.originElevationMeters) + edge)});
    const double deltaSouth = std::max({static_cast<double>(key.originSouthMeters) - pointChartMeters.z, 0.0,
                                        pointChartMeters.z - (static_cast<double>(key.originSouthMeters) + edge)});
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

VolumetricHorizontalFootprintPlan evaluateVolumetricHorizontalFootprintPlan(
    const surfaceExplorer::SurfaceExplorer& explorer, const surfaceExplorer::PlanetarySurfaceRelief& planetary,
    double radiusMeters, std::int32_t westMeters, std::int32_t northMeters, std::uint32_t brickEdgeMeters,
    std::uint32_t& triangleHintInOut, const surfaceExplorer::SurfaceRelief* liveRelief) noexcept {
    VolumetricHorizontalFootprintPlan plan{};
    if (brickEdgeMeters == 0U) {
        return plan;
    }
    const double minimumEast = static_cast<double>(westMeters);
    const double edgeDouble = static_cast<double>(brickEdgeMeters);
    const double maximumEast = minimumEast + edgeDouble;
    const double minimumSouth = static_cast<double>(northMeters);
    const double maximumSouth = minimumSouth + edgeDouble;
    const std::array<glm::dvec2, 5U> probePoints{{
        {minimumEast, minimumSouth},
        {maximumEast, minimumSouth},
        {minimumEast, maximumSouth},
        {maximumEast, maximumSouth},
        {minimumEast + 0.5 * edgeDouble, minimumSouth + 0.5 * edgeDouble},
    }};

    double minimumBedMeters = std::numeric_limits<double>::infinity();
    double maximumBedMeters = -std::numeric_limits<double>::infinity();
    const double voxelSpacingMeters = edgeDouble / static_cast<double>(volumetricBrickCellsPerSide);
    const double sculptingLevelOfDetailWeight = computeVolumetricLevelOfDetailSculptingWeight(brickEdgeMeters);
    std::array<VolumetricTerrainColumnContext, 5U> probeSamples{};
    bool allProbesAbyssalWater = true;
    const bool includeDepositedVoxels =
        brickEdgeMeters <= static_cast<std::uint32_t>(surfaceExplorer::smallestSurfaceChunkMeters);
    for (std::size_t probeIndex = 0U; probeIndex < probePoints.size(); ++probeIndex) {
        VolumetricTerrainColumnContext& sample = probeSamples[probeIndex];
        sample = sampleVolumetricTerrainColumn(explorer, planetary, radiusMeters, probePoints[probeIndex],
                                               triangleHintInOut, voxelSpacingMeters, sculptingLevelOfDetailWeight,
                                               nullptr, nullptr, liveRelief, includeDepositedVoxels);
        plan.hasWater = plan.hasWater || sample.hasWater;
        plan.hasConsolidatedSeaIce = plan.hasConsolidatedSeaIce || sample.consolidatedSeaIce;
        plan.hasPlanetaryConsolidatedSeaIce = plan.hasPlanetaryConsolidatedSeaIce || sample.planetaryConsolidatedSeaIce;
        allProbesAbyssalWater = allProbesAbyssalWater && sample.hasWater && !sample.consolidatedSeaIce &&
                                sample.waterDepthMeters >= volumetricAbyssalExclusionDepthMeters;
        minimumBedMeters = std::min(minimumBedMeters, sample.solidBedElevationMeters);
        maximumBedMeters = std::max(maximumBedMeters, sample.solidBedElevationMeters);
    }
    plan.allProbesAbyssalWater = allProbesAbyssalWater;
    if (!std::isfinite(minimumBedMeters) || !std::isfinite(maximumBedMeters)) {
        return plan;
    }

    const double northEdgeEastGradient =
        (probeSamples[1U].solidBedElevationMeters - probeSamples[0U].solidBedElevationMeters) / edgeDouble;
    const double southEdgeEastGradient =
        (probeSamples[3U].solidBedElevationMeters - probeSamples[2U].solidBedElevationMeters) / edgeDouble;
    const double westEdgeSouthGradient =
        (probeSamples[2U].solidBedElevationMeters - probeSamples[0U].solidBedElevationMeters) / edgeDouble;
    const double eastEdgeSouthGradient =
        (probeSamples[3U].solidBedElevationMeters - probeSamples[1U].solidBedElevationMeters) / edgeDouble;
    const std::array<glm::dvec2, 5U> edgeGradients{{
        {northEdgeEastGradient, westEdgeSouthGradient},
        {northEdgeEastGradient, eastEdgeSouthGradient},
        {southEdgeEastGradient, westEdgeSouthGradient},
        {southEdgeEastGradient, eastEdgeSouthGradient},
        {0.5 * (northEdgeEastGradient + southEdgeEastGradient), 0.5 * (westEdgeSouthGradient + eastEdgeSouthGradient)},
    }};
    double maximumSlopeObserved = 0.0;
    double maximumUndercutMarginMeters = 0.50;
    double maximumOverhangMarginMeters = 0.50;
    bool hasLandArchetypeProbe = false;
    for (std::size_t probeIndex = 0U; probeIndex < probeSamples.size(); ++probeIndex) {
        VolumetricTerrainColumnContext& sample = probeSamples[probeIndex];
        sample.macroGradientEast = edgeGradients[probeIndex].x;
        sample.macroGradientSouth = edgeGradients[probeIndex].y;
        maximumSlopeObserved = std::max({maximumSlopeObserved, sample.macroSlopeMagnitude,
                                         std::hypot(sample.macroGradientEast, sample.macroGradientSouth)});
        hasLandArchetypeProbe = hasLandArchetypeProbe || (!sample.isArchetypeFallbackGrey &&
                                                          detail::isLandArchetypeIdentifier(sample.primaryArchetype));
        const detail::VolumetricColumnVerticalExtents extents =
            detail::computeVolumetricColumnVerticalExtentsMeters(sample);
        maximumUndercutMarginMeters = std::max(maximumUndercutMarginMeters, extents.undercutMeters);
        maximumOverhangMarginMeters = std::max(maximumOverhangMarginMeters, extents.overhangAndCryosphereMeters);
    }

    // Pad conservatively for steep slopes, coarse land-archetype macro relief, and live overlays; O(1) brick culling
    // discards empty air/solid slabs immediately.
    const double originOffsetMeters = computeVolumetricHorizontalCornerOriginOffsetMeters(voxelSpacingMeters);
    const double liveOverlayExpansionMeters = detail::computeVolumetricLiveOverlayVerticalExpansionMeters(
        liveRelief, explorer, radiusMeters, {minimumEast - originOffsetMeters, minimumSouth - originOffsetMeters},
        {maximumEast + originOffsetMeters, maximumSouth + originOffsetMeters}, minimumBedMeters, maximumBedMeters,
        true);
    const double landArchetypeReliefPadMeters =
        (hasLandArchetypeProbe && brickEdgeMeters >= 64U) ? std::min(0.25 * edgeDouble, 64.0) : 0.0;
    const double interiorReliefPadMeters = 0.14 * edgeDouble * std::min(maximumSlopeObserved, 1.5) +
                                           originOffsetMeters * std::min(maximumSlopeObserved, 2.0) +
                                           landArchetypeReliefPadMeters;
    const double minimumEnvelopeMeters =
        minimumBedMeters - maximumUndercutMarginMeters - interiorReliefPadMeters - liveOverlayExpansionMeters;
    const double maximumEnvelopeMeters =
        maximumBedMeters + maximumOverhangMarginMeters + interiorReliefPadMeters + liveOverlayExpansionMeters;
    plan.minimumSlabIndex = static_cast<std::int64_t>(std::floor(minimumEnvelopeMeters / edgeDouble));
    plan.maximumSlabIndex = static_cast<std::int64_t>(std::floor(maximumEnvelopeMeters / edgeDouble));
    plan.valid = plan.minimumSlabIndex <= plan.maximumSlabIndex;
    return plan;
}

std::vector<VolumetricTerrainBrickKey> planVolumetricTerrainBricks(
    const surfaceExplorer::SurfaceExplorer& explorer, const surfaceExplorer::PlanetarySurfaceRelief& planetary,
    double radiusMeters, const surfaceExplorer::SurfaceChunkStream& chunkStream, glm::dvec2 observerChartMeters,
    const surfaceExplorer::SurfaceRelief* liveRelief) {
    std::vector<VolumetricTerrainBrickKey> brickKeys;
    if (!planetary.grid || !(radiusMeters > 0.0) || chunkStream.chunks.empty()) {
        return brickKeys;
    }
    const glm::dvec3 observerDirectionUnit = surfaceExplorer::surfaceGroundDirection(explorer, radiusMeters);
    if (!isGeologicalVolumeStackActiveAtDirection(liveRelief, observerDirectionUnit, radiusMeters)) {
        static_cast<void>(stratifiedContinuum::ensureNearFieldStratifiedMatterVolumeTiles(
            liveRelief, observerDirectionUnit, radiusMeters, nullptr));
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

        const VolumetricHorizontalFootprintPlan footprintPlan = evaluateVolumetricHorizontalFootprintPlan(
            explorer, planetary, radiusMeters, chunk.westMeters, chunk.northMeters,
            static_cast<std::uint32_t>(chunk.edgeMeters), triangleHint, liveRelief);
        if (!footprintPlan.valid) {
            continue;
        }
        for (std::int64_t slabIndex = footprintPlan.minimumSlabIndex; slabIndex <= footprintPlan.maximumSlabIndex;
             ++slabIndex) {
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
    std::vector<std::pair<double, VolumetricTerrainBrickKey>> prioritized;
    prioritized.reserve(plannedBricks.size());
    for (const VolumetricTerrainBrickKey& key : plannedBricks) {
        if (key.brickEdgeMeters > volumetricMaximumCollisionBrickEdgeMeters) {
            continue;
        }
        const double distanceMeters = computeThreeDimensionalBrickDistanceMeters(key, playerChartMeters);
        if (distanceMeters <= selectionRadiusMeters) {
            prioritized.emplace_back(distanceMeters, key);
        }
    }
    std::sort(prioritized.begin(), prioritized.end(), [](const auto& first, const auto& second) noexcept {
        return first.first != second.first ? (first.first < second.first) : (first.second < second.second);
    });
    collisionBricks.reserve(prioritized.size());
    for (const auto& entry : prioritized) {
        collisionBricks.push_back(entry.second);
    }
    return collisionBricks;
}

} // namespace derivean::engine::surfaceVolumetricTerrain
