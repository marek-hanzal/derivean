#include "surface-volumetric-terrain/fn/PlanVisibleVolumetricChunks.hpp"

#include "regional-surface-geometry/constant/RegionalSurfaceGeometry.hpp"
#include "seismic-mechanics/fn/EvaluateLiveSeismicLedger.hpp"
#include "surface-bolides/fn/EvaluateLiveBolideCraterLedger.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "surface-volumetric-terrain/constant/VolumetricTerrainConstants.hpp"
#include "surface-volumetric-terrain/fn/SampleVolumetricTerrainColumn.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <limits>
#include <tuple>
#include <unordered_set>

namespace derivean::render::world {
namespace {

[[nodiscard]] double computeHorizontalChunkDistanceMeters(glm::dvec2 observerChartMeters, double minimumEastMeters,
                                                          double maximumEastMeters, double minimumSouthMeters,
                                                          double maximumSouthMeters) noexcept {
    const double deltaEast =
        std::max({minimumEastMeters - observerChartMeters.x, 0.0, observerChartMeters.x - maximumEastMeters});
    const double deltaSouth =
        std::max({minimumSouthMeters - observerChartMeters.y, 0.0, observerChartMeters.y - maximumSouthMeters});
    return std::hypot(deltaEast, deltaSouth);
}

[[nodiscard]] VolumetricTerrainChunkPlanEntry evaluateStaticChunkPlanEntry(
    const engine::surfaceExplorer::SurfaceExplorer& explorer,
    const engine::surfaceExplorer::PlanetarySurfaceRelief& planetary, double planetRadiusMeters,
    glm::dvec2 observerChartMeters, const SurfaceChunkBoundsKey& boundsKey, std::uint32_t& triangleHintInOut) noexcept {
    using namespace engine::surfaceVolumetricTerrain;
    VolumetricTerrainChunkPlanEntry entry{};
    const double minimumEast = static_cast<double>(boundsKey.westMeters);
    const double edgeDouble = static_cast<double>(boundsKey.edgeMeters);
    const double maximumEast = minimumEast + edgeDouble;
    const double minimumSouth = static_cast<double>(boundsKey.northMeters);
    const double maximumSouth = minimumSouth + edgeDouble;
    const std::array<glm::dvec2, 5U> probePoints{{
        {minimumEast, minimumSouth},
        {maximumEast, minimumSouth},
        {minimumEast, maximumSouth},
        {maximumEast, maximumSouth},
        {0.5 * (minimumEast + maximumEast), 0.5 * (minimumSouth + maximumSouth)},
    }};

    double minimumBedMeters = std::numeric_limits<double>::infinity();
    double maximumBedMeters = -std::numeric_limits<double>::infinity();
    double maximumSlopeObserved = 0.0;
    const double voxelSpacingMeters = edgeDouble / static_cast<double>(volumetricBrickCellsPerSide);
    for (const glm::dvec2& probePoint : probePoints) {
        const VolumetricTerrainColumnContext sample =
            sampleVolumetricTerrainColumn(explorer, planetary, planetRadiusMeters, probePoint, observerChartMeters,
                                          triangleHintInOut, voxelSpacingMeters);
        entry.hasWater = entry.hasWater || sample.hasWater;
        entry.hasConsolidatedSeaIce = entry.hasConsolidatedSeaIce || sample.consolidatedSeaIce;
        minimumBedMeters = std::min(minimumBedMeters, sample.solidBedElevationMeters);
        maximumBedMeters = std::max(maximumBedMeters, sample.solidBedElevationMeters);
        maximumSlopeObserved = std::max(maximumSlopeObserved, sample.macroSlopeMagnitude);
    }
    if (!std::isfinite(minimumBedMeters) || !std::isfinite(maximumBedMeters)) {
        return entry;
    }

    const double interiorReliefPaddingMeters = 0.12 * edgeDouble * std::min(maximumSlopeObserved, 1.5);
    entry.minimumSlabIndex = static_cast<std::int64_t>(std::floor(
        (minimumBedMeters - volumetricMaximumUndercutMarginMeters - interiorReliefPaddingMeters) / edgeDouble));
    entry.maximumSlabIndex = static_cast<std::int64_t>(std::floor(
        (maximumBedMeters + volumetricMaximumOverhangAndSnowMarginMeters + interiorReliefPaddingMeters) / edgeDouble));
    entry.valid = entry.minimumSlabIndex <= entry.maximumSlabIndex;
    return entry;
}

} // namespace

bool isVolumetricTerrainEligible(const engine::surfaceExplorer::SurfaceRelief* relief) noexcept {
    if (relief == nullptr || !relief->planetaryCells) {
        return false;
    }
    const auto& planetary = *relief->planetaryCells;
    return engine::surfaceExplorer::hasValidPlanetarySurfaceRelief(planetary) && planetary.processFields.valid &&
           !planetary.hasAuthoritativeMoltenSurface;
}

void planVisibleVolumetricTerrainBricks(
    std::span<const glm::vec4> candidateStaticChunks, const engine::surfaceExplorer::SurfaceExplorer& explorer,
    const engine::surfaceExplorer::SurfaceRelief& relief, double planetRadiusMeters, glm::dvec2 observerChartMeters,
    VolumetricChunkPlanCacheMap& chunkPlanCacheInOut, std::vector<PlannedVolumetricStaticChunk>& plannedChunksOut,
    std::vector<engine::surfaceVolumetricTerrain::VolumetricTerrainBrickKey>& orderedRequestedBricksOut) {
    using namespace engine::surfaceVolumetricTerrain;
    plannedChunksOut.clear();
    orderedRequestedBricksOut.clear();
    if (!isVolumetricTerrainEligible(&relief) || candidateStaticChunks.empty()) {
        return;
    }

    const auto& planetary = *relief.planetaryCells;
    const bool hasLiveBolideCraters =
        relief.liveBolideCraters && engine::surfaceBolides::hasActiveLiveBolideCraters(relief.liveBolideCraters.get());
    const bool hasLiveSeismicEdits =
        relief.liveSeismicEdits && engine::seismicMechanics::hasActiveLiveSeismicEdits(relief.liveSeismicEdits.get());
    const auto maximumWaterBrickEdge = static_cast<std::int32_t>(maximumTranslucentWaterChunkMeters);

    std::uint32_t triangleHint = engine::surfaceExplorer::invalidDelaunayTriangleHint;

    struct AcceptedChunkPlan {
        SurfaceChunkBoundsKey boundsKey{};
        double distanceFromObserverMeters = 0.0;
        std::int64_t minimumSlabIndex = 0;
        std::int64_t maximumSlabIndex = 0;
        std::uint8_t coarseEdgesMask = 0U;
    };

    std::vector<AcceptedChunkPlan> acceptedChunks;
    acceptedChunks.reserve(candidateStaticChunks.size());
    std::unordered_set<SurfaceChunkBoundsKey, SurfaceChunkBoundsKeyHash> acceptedBoundsSet;
    acceptedBoundsSet.reserve(candidateStaticChunks.size() * 2U);

    for (const glm::vec4& chunkHeader : candidateStaticChunks) {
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
        if (radialDistanceMeters >= volumetricTerrainCutoffRadiusMeters) {
            continue;
        }

        const glm::dvec2 minimumChart{minimumEast, minimumSouth};
        const glm::dvec2 maximumChart{minimumEast + edgeDouble, minimumSouth + edgeDouble};
        if (hasLiveBolideCraters &&
            engine::surfaceBolides::chartBoundsOverlapLiveBolideCraters(
                *relief.liveBolideCraters, explorer, planetRadiusMeters, minimumChart, maximumChart)) {
            continue;
        }
        if (hasLiveSeismicEdits &&
            engine::seismicMechanics::chartBoundsOverlapLiveSeismicEdits(
                *relief.liveSeismicEdits, explorer, planetRadiusMeters, minimumChart, maximumChart)) {
            continue;
        }

        const SurfaceChunkBoundsKey boundsKey{westMeters, northMeters, edgeMeters};
        auto [iterator, inserted] = chunkPlanCacheInOut.try_emplace(boundsKey);
        if (inserted) {
            iterator->second = evaluateStaticChunkPlanEntry(explorer, planetary, planetRadiusMeters,
                                                            observerChartMeters, boundsKey, triangleHint);
        }
        const VolumetricTerrainChunkPlanEntry& entry = iterator->second;
        if (!entry.valid || entry.hasConsolidatedSeaIce) {
            continue;
        }
        // Chunks larger than 32 m render ocean water directly in Pass 1 (no Pass-2 translucent water), so keep them on
        // the heightfield whenever open water touches the chunk while dry 64 m land chunks still render volumetrically.
        if (entry.hasWater && edgeMeters > maximumWaterBrickEdge) {
            continue;
        }

        const auto coarseEdgesMask =
            static_cast<std::uint8_t>(static_cast<unsigned>(std::lround(chunkHeader.w)) & 0x0FU);
        acceptedChunks.push_back(AcceptedChunkPlan{
            .boundsKey = boundsKey,
            .distanceFromObserverMeters = radialDistanceMeters,
            .minimumSlabIndex = entry.minimumSlabIndex,
            .maximumSlabIndex = entry.maximumSlabIndex,
            .coarseEdgesMask = coarseEdgesMask,
        });
        acceptedBoundsSet.insert(boundsKey);
    }

    // Seal every side bordering a coarser volumetric brick OR any heightfield chunk (512 m cutoff, coastal water,
    // sea ice, or live craters) without disturbing interior same-LOD or finer-neighbor volumetric boundaries.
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

    // Prioritize nearest chunks first so progressive streaming resolves foreground relief before distant rings.
    std::ranges::stable_sort(plannedChunksOut, [](const PlannedVolumetricStaticChunk& first,
                                                  const PlannedVolumetricStaticChunk& second) noexcept {
        return first.distanceFromObserverMeters < second.distanceFromObserverMeters;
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
