#include "surface-volumetric-terrain/fn/PlanVisibleVolumetricChunks.hpp"

#include "breakline-meshlets/constant/ThreeBandTerrainBoundaryConstants.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-volumetric-terrain/constant/VolumetricTerrainConstants.hpp"
#include "surface-volumetric-terrain/constant/VolumetricTerrainRenderConstants.hpp"
#include "surface-volumetric-terrain/fn/PlanVolumetricTerrainBricks.hpp"
#include "surface-volumetric-terrain/fn/VolumetricTerrainEligibility.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <tuple>
#include <unordered_set>

namespace derivean::render::world {
namespace {

constexpr std::size_t volumetricChunkPlanCacheMaximumEntries = 4'096U;

[[nodiscard]] VolumetricTerrainChunkPlanEntry evaluateStaticChunkPlanEntry(
    const engine::surfaceExplorer::SurfaceExplorer& explorer,
    const engine::surfaceExplorer::PlanetarySurfaceRelief& planetary,
    const engine::surfaceExplorer::SurfaceRelief& relief, double planetRadiusMeters,
    const SurfaceChunkBoundsKey& boundsKey, std::uint32_t& triangleHintInOut) noexcept {
    const auto plan = engine::surfaceVolumetricTerrain::evaluateVolumetricHorizontalFootprintPlan(
        explorer, planetary, planetRadiusMeters, boundsKey.westMeters, boundsKey.northMeters,
        static_cast<std::uint32_t>(boundsKey.edgeMeters), triangleHintInOut, &relief);
    const bool footprintHasSeaIce = plan.hasConsolidatedSeaIce || plan.hasPlanetaryConsolidatedSeaIce;
    return VolumetricTerrainChunkPlanEntry{
        .minimumSlabIndex = plan.minimumSlabIndex,
        .maximumSlabIndex = plan.maximumSlabIndex,
        .liveOverlayMask =
            computeChunkPlanLiveOverlayMask(boundsKey, footprintHasSeaIce, relief, explorer, planetRadiusMeters),
        .hasWater = plan.hasWater,
        .hasConsolidatedSeaIce = plan.hasConsolidatedSeaIce,
        .hasPlanetaryConsolidatedSeaIce = plan.hasPlanetaryConsolidatedSeaIce,
        .allProbesAbyssalWater = plan.allProbesAbyssalWater,
        .valid = plan.valid,
    };
}

} // namespace

bool isVolumetricTerrainEligible(const engine::surfaceExplorer::SurfaceRelief* relief) noexcept {
    return engine::surfaceVolumetricTerrain::isVolumetricTerrainPlanetEligible(relief);
}

void planVisibleVolumetricTerrainBricks(
    std::span<const glm::vec4> candidateBandAChunks, const engine::surfaceExplorer::SurfaceExplorer& explorer,
    const engine::surfaceExplorer::SurfaceRelief& relief, double planetRadiusMeters, glm::dvec2 observerChartMeters,
    VolumetricChunkPlanCacheMap& chunkPlanCacheInOut, std::vector<PlannedVolumetricStaticChunk>& plannedChunksOut,
    std::vector<engine::surfaceVolumetricTerrain::VolumetricTerrainBrickKey>& orderedRequestedBricksOut,
    const CoveredVolumetricStaticChunkSet* cameraOwnedKeys, core::WorkQueue* workQueue) {
    using namespace engine::surfaceVolumetricTerrain;
    plannedChunksOut.clear();
    orderedRequestedBricksOut.clear();
    if (!isVolumetricTerrainEligible(&relief) || candidateBandAChunks.empty()) {
        return;
    }

    const auto& planetary = *relief.planetaryCells;
    const double maximumHysteresisRadiusMeters =
        volumetricTerrainCutoffRadiusMeters * engine::threeBandTerrain::canonicalBandHysteresisDemoteScale + 1.0;
    std::uint32_t triangleHint = engine::surfaceExplorer::invalidDelaunayTriangleHint;

    struct AcceptedChunkPlan {
        SurfaceChunkBoundsKey boundsKey{};
        double distanceFromObserverMeters = 0.0;
        std::int64_t minimumSlabIndex = 0;
        std::int64_t maximumSlabIndex = 0;
        std::uint8_t coarseEdgesMask = 0U;
    };

    struct FilteredCandidateChunk {
        SurfaceChunkBoundsKey boundsKey{};
        double distanceFromObserverMeters = 0.0;
        std::uint8_t coarseEdgesMask = 0U;
    };

    std::vector<FilteredCandidateChunk> filteredCandidates;
    filteredCandidates.reserve(candidateBandAChunks.size());
    std::vector<SurfaceChunkBoundsKey> missingCacheKeys;
    std::unordered_set<SurfaceChunkBoundsKey, SurfaceChunkBoundsKeyHash> visitedBoundsKeys;
    visitedBoundsKeys.reserve(candidateBandAChunks.size() * 2U);

    for (const glm::vec4& chunkHeader : candidateBandAChunks) {
        const auto edgeMeters = static_cast<std::int32_t>(std::lround(chunkHeader.z));
        if (edgeMeters < static_cast<std::int32_t>(volumetricMinimumBrickEdgeMeters) ||
            edgeMeters > static_cast<std::int32_t>(volumetricMaximumBrickEdgeMeters)) {
            continue;
        }
        const auto westMeters = static_cast<std::int32_t>(std::lround(chunkHeader.x));
        const auto northMeters = static_cast<std::int32_t>(std::lround(chunkHeader.y));
        const double minimumEast = static_cast<double>(westMeters);
        const double minimumSouth = static_cast<double>(northMeters);
        const double edgeDouble = static_cast<double>(edgeMeters);
        const double radialDistanceMeters = computeHorizontalChunkDistanceMeters(
            observerChartMeters, minimumEast, minimumEast + edgeDouble, minimumSouth, minimumSouth + edgeDouble);
        const SurfaceChunkBoundsKey boundsKey{westMeters, northMeters, edgeMeters};
        const bool isOffScreenShadowOnly = cameraOwnedKeys != nullptr && !cameraOwnedKeys->contains(boundsKey);
        const double maximumCandidateRadiusMeters =
            isOffScreenShadowOnly ? volumetricOffScreenShadowCasterCutoffRadiusMeters : maximumHysteresisRadiusMeters;
        if (radialDistanceMeters > maximumCandidateRadiusMeters) {
            continue;
        }
        if (visitedBoundsKeys.insert(boundsKey).second && !chunkPlanCacheInOut.contains(boundsKey)) {
            missingCacheKeys.push_back(boundsKey);
        }
        const auto coarseEdgesMask =
            static_cast<std::uint8_t>(static_cast<unsigned>(std::lround(chunkHeader.w)) & 0x0FU);
        filteredCandidates.push_back({boundsKey, radialDistanceMeters, coarseEdgesMask});
    }

    if (!missingCacheKeys.empty()) {
        std::vector<VolumetricTerrainChunkPlanEntry> computedEntries(missingCacheKeys.size());
        if (workQueue != nullptr && missingCacheKeys.size() >= 4U) {
            workQueue->runBatch(missingCacheKeys.size(), [&](std::size_t index) noexcept {
                std::uint32_t workerHint = engine::surfaceExplorer::invalidDelaunayTriangleHint;
                computedEntries[index] = evaluateStaticChunkPlanEntry(explorer, planetary, relief, planetRadiusMeters,
                                                                      missingCacheKeys[index], workerHint);
            });
        } else {
            for (std::size_t index = 0U; index < missingCacheKeys.size(); ++index) {
                computedEntries[index] = evaluateStaticChunkPlanEntry(explorer, planetary, relief, planetRadiusMeters,
                                                                      missingCacheKeys[index], triangleHint);
            }
        }
        for (std::size_t index = 0U; index < missingCacheKeys.size(); ++index) {
            chunkPlanCacheInOut.emplace(missingCacheKeys[index], computedEntries[index]);
        }
    }

    std::vector<AcceptedChunkPlan> acceptedChunks;
    acceptedChunks.reserve(filteredCandidates.size());
    std::unordered_set<SurfaceChunkBoundsKey, SurfaceChunkBoundsKeyHash> acceptedBoundsSet;
    acceptedBoundsSet.reserve(filteredCandidates.size() * 2U);
    for (const FilteredCandidateChunk& candidate : filteredCandidates) {
        const auto cacheIterator = chunkPlanCacheInOut.find(candidate.boundsKey);
        if (cacheIterator == chunkPlanCacheInOut.end() || !cacheIterator->second.valid) {
            continue;
        }
        const VolumetricTerrainChunkPlanEntry& entry = cacheIterator->second;
        acceptedChunks.push_back(AcceptedChunkPlan{
            .boundsKey = candidate.boundsKey,
            .distanceFromObserverMeters = candidate.distanceFromObserverMeters,
            .minimumSlabIndex = entry.minimumSlabIndex,
            .maximumSlabIndex = entry.maximumSlabIndex,
            .coarseEdgesMask = candidate.coarseEdgesMask,
        });
        acceptedBoundsSet.insert(candidate.boundsKey);
    }

    if (chunkPlanCacheInOut.size() > volumetricChunkPlanCacheMaximumEntries) {
        std::erase_if(chunkPlanCacheInOut, [&](const auto& cacheEntry) noexcept {
            return !visitedBoundsKeys.contains(cacheEntry.first);
        });
    }

    // Seal every side bordering a coarser volumetric brick OR any heightfield chunk (volumetric cutoff, coastal water,
    // sea ice, fallback ancestors, or live craters) without disturbing interior same-LOD or finer-neighbor boundaries.
    const auto hasSameOrFinerNeighbor = [&](const SurfaceChunkBoundsKey& bounds, std::int32_t stepEast,
                                            std::int32_t stepSouth) noexcept -> bool {
        const std::int32_t edge = bounds.edgeMeters;
        if (acceptedBoundsSet.contains(
                {bounds.westMeters + stepEast * edge, bounds.northMeters + stepSouth * edge, edge})) {
            return true;
        }
        if (edge <= static_cast<std::int32_t>(volumetricMinimumBrickEdgeMeters)) {
            return false;
        }
        const std::int32_t half = edge / 2;
        if (stepEast != 0) {
            const std::int32_t neighborWest = stepEast < 0 ? (bounds.westMeters - half) : (bounds.westMeters + edge);
            return acceptedBoundsSet.contains({neighborWest, bounds.northMeters, half}) &&
                   acceptedBoundsSet.contains({neighborWest, bounds.northMeters + half, half});
        }
        const std::int32_t neighborNorth = stepSouth < 0 ? (bounds.northMeters - half) : (bounds.northMeters + edge);
        return acceptedBoundsSet.contains({bounds.westMeters, neighborNorth, half}) &&
               acceptedBoundsSet.contains({bounds.westMeters + half, neighborNorth, half});
    };
    constexpr std::array<std::tuple<std::uint8_t, std::int32_t, std::int32_t>, 4U> cardinalSides{{
        {engine::surfaceExplorer::westCoarseEdge, -1, 0},
        {engine::surfaceExplorer::eastCoarseEdge, 1, 0},
        {engine::surfaceExplorer::northCoarseEdge, 0, -1},
        {engine::surfaceExplorer::southCoarseEdge, 0, 1},
    }};
    plannedChunksOut.reserve(acceptedChunks.size());
    for (AcceptedChunkPlan& accepted : acceptedChunks) {
        const auto& bounds = accepted.boundsKey;
        std::uint8_t resolvedMask = accepted.coarseEdgesMask;
        for (const auto& [edgeBit, stepEast, stepSouth] : cardinalSides) {
            if ((resolvedMask & edgeBit) == 0U && !hasSameOrFinerNeighbor(bounds, stepEast, stepSouth)) {
                resolvedMask |= edgeBit;
            }
        }
        PlannedVolumetricStaticChunk plannedChunk{bounds, accepted.distanceFromObserverMeters, {}};
        plannedChunk.brickKeys.reserve(
            static_cast<std::size_t>(accepted.maximumSlabIndex - accepted.minimumSlabIndex + 1));
        for (std::int64_t slabIndex = accepted.minimumSlabIndex; slabIndex <= accepted.maximumSlabIndex; ++slabIndex) {
            plannedChunk.brickKeys.push_back(
                {bounds.westMeters, static_cast<std::int32_t>(slabIndex * bounds.edgeMeters), bounds.northMeters,
                 static_cast<std::uint32_t>(bounds.edgeMeters), resolvedMask});
        }
        plannedChunksOut.push_back(std::move(plannedChunk));
    }

    // Prioritize frustum-visible camera chunks (center-weighted by view ray) ahead of immediate behind-camera
    // collision/shadow chunks and distant off-screen shadow rings without affecting camera-independent brick keys.
    const double yaw = engine::surfaceExplorer::surfaceChartYawRadians(explorer);
    const glm::dvec2 forwardChart{std::sin(yaw), -std::cos(yaw)};
    const auto streamSortKey = [&](const PlannedVolumetricStaticChunk& chunk) noexcept {
        const double half = 0.5 * static_cast<double>(chunk.chunkBoundsKey.edgeMeters);
        const double deltaEast = static_cast<double>(chunk.chunkBoundsKey.westMeters) + half - observerChartMeters.x;
        const double deltaSouth = static_cast<double>(chunk.chunkBoundsKey.northMeters) + half - observerChartMeters.y;
        const double horizontalLength = std::hypot(deltaEast, deltaSouth);
        const double forwardAlignment =
            horizontalLength > 1.0e-6 ? ((deltaEast * forwardChart.x + deltaSouth * forwardChart.y) / horizontalLength)
                                      : 1.0;
        if (cameraOwnedKeys != nullptr) {
            if (cameraOwnedKeys->contains(chunk.chunkBoundsKey)) {
                return chunk.distanceFromObserverMeters * (1.0 + 0.15 * (1.0 - forwardAlignment));
            }
            const double offScreenPenalty = chunk.distanceFromObserverMeters <= 32.0 ? 5'000.0 : 10'000.0;
            return chunk.distanceFromObserverMeters + offScreenPenalty;
        }
        const bool forward = chunk.distanceFromObserverMeters <= 48.0 || forwardAlignment >= -0.25;
        return chunk.distanceFromObserverMeters + (forward ? 0.0 : 10'000.0);
    };
    std::ranges::stable_sort(plannedChunksOut, [&](const PlannedVolumetricStaticChunk& first,
                                                   const PlannedVolumetricStaticChunk& second) noexcept {
        return streamSortKey(first) < streamSortKey(second);
    });

    std::unordered_set<VolumetricTerrainBrickKey, VolumetricTerrainBrickKeyHash> seenBrickKeys;
    seenBrickKeys.reserve(plannedChunksOut.size() * 2U);
    orderedRequestedBricksOut.reserve(plannedChunksOut.size() * 2U);
    for (const PlannedVolumetricStaticChunk& chunk : plannedChunksOut) {
        for (const VolumetricTerrainBrickKey& brickKey : chunk.brickKeys) {
            if (seenBrickKeys.insert(brickKey).second) {
                orderedRequestedBricksOut.push_back(brickKey);
            }
        }
    }
}

} // namespace derivean::render::world
