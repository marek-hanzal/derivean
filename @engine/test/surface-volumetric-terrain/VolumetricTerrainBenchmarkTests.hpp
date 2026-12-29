#pragma once

#include "surface-chunk-stream/fn/UpdateSurfaceChunkStream.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "surface-volumetric-terrain/VolumetricTerrainTestFixtures.hpp"
#include "surface-volumetric-terrain/fn/BuildVolumetricTerrainBrick.hpp"
#include "surface-volumetric-terrain/fn/EvaluateVolumetricTerrainMatter.hpp"
#include "surface-volumetric-terrain/fn/PlanVolumetricTerrainBricks.hpp"
#include "surface-volumetric-terrain/fn/SampleVolumetricTerrainColumn.hpp"
#include "surface-volumetric-terrain/service/VolumetricTerrainBrickCache.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <glm/geometric.hpp>
#include <limits>
#include <vector>

namespace derivean::engine::test::volumetricBenchmarks {

using namespace derivean::engine::surfaceVolumetricTerrain;
using namespace derivean::engine::test::volumetricFixtures;

[[nodiscard]] inline bool checkHorizonTaperAndMagmaOceanIsolation() {
    const auto explorer = makeMidLatitudeVolumetricExplorer();
    const auto canyonPlanet = buildSyntheticVolumetricPlanet(explorer, SyntheticVolumetricPlanetConfiguration{
                                                                           .baseElevationMeters = 120.0,
                                                                           .eastSlopeGradient = 1.15,
                                                                           .coarseSiliciclasticMeters = 240.0f,
                                                                           .fineSiliciclasticMeters = 160.0f,
                                                                           .lithificationFraction = 0.90f,
                                                                           .brittleDamage = 0.45f,
                                                                       });

    std::uint32_t hint = surfaceExplorer::invalidDelaunayTriangleHint;
    const VolumetricTerrainColumnContext nearColumn =
        sampleVolumetricTerrainColumn(explorer, *canyonPlanet, testEarthRadiusMeters, {20.0, 0.0}, hint, 0.25,
                                      computeVolumetricLevelOfDetailSculptingWeight(4U));
    const VolumetricTerrainColumnContext midColumn =
        sampleVolumetricTerrainColumn(explorer, *canyonPlanet, testEarthRadiusMeters, {2'048.0, 0.0}, hint, 16.0,
                                      computeVolumetricLevelOfDetailSculptingWeight(256U));
    const VolumetricTerrainColumnContext cutoffColumn =
        sampleVolumetricTerrainColumn(explorer, *canyonPlanet, testEarthRadiusMeters, {3'072.0, 0.0}, hint, 32.0,
                                      computeVolumetricLevelOfDetailSculptingWeight(512U));

    const double cutoffErrorMeters = std::abs(evaluateVolumetricTerrainSignedDistanceMeters(
        cutoffColumn, {3'072.0, cutoffColumn.solidBedElevationMeters, 0.0}));

    const auto magmaPlanet = buildSyntheticVolumetricPlanet(explorer, SyntheticVolumetricPlanetConfiguration{
                                                                          .baseElevationMeters = 120.0,
                                                                          .eastSlopeGradient = 0.85,
                                                                          .surfaceTemperatureKelvin = 1'450.0f,
                                                                          .liquidMassFraction = 0.85f,
                                                                          .hasAuthoritativeMoltenSurface = true,
                                                                          .coarseSiliciclasticMeters = 180.0f,
                                                                          .lithificationFraction = 0.85f,
                                                                          .brittleDamage = 0.50f,
                                                                      });
    const VolumetricTerrainColumnContext magmaColumn =
        sampleVolumetricTerrainColumn(explorer, *magmaPlanet, testEarthRadiusMeters, {4.0, 2.0}, hint, 0.25, 1.0);
    const double magmaDisplacementMeters = std::abs(
        evaluateVolumetricTerrainSignedDistanceMeters(magmaColumn, {4.0, magmaColumn.solidBedElevationMeters, 2.0}));
    const VolumetricTerrainMatterSample magmaMatter =
        evaluateVolumetricTerrainMatter(magmaColumn, {4.0, magmaColumn.solidBedElevationMeters, 2.0}, {0.0, 1.0, 0.0});

    const bool passed = nearColumn.sculptingLevelOfDetailWeight == 1.0 &&
                        midColumn.sculptingLevelOfDetailWeight == 1.0 &&
                        cutoffColumn.sculptingLevelOfDetailWeight == 0.0 && cutoffErrorMeters < 1.0e-6 &&
                        magmaDisplacementMeters < 1.0e-6 && magmaMatter.authoritativeMoltenPlate &&
                        magmaMatter.primaryMatterClass == volumetricMatterMoltenSilicateCrust;
    std::printf("[volumetric-terrain] lod-taper-and-magma weight=(%.3f,%.3f,%.3f) cutoffErr=%.2e m magmaErr=%.2e m "
                "moltenPlate=%d\n",
                nearColumn.sculptingLevelOfDetailWeight, midColumn.sculptingLevelOfDetailWeight,
                cutoffColumn.sculptingLevelOfDetailWeight, cutoffErrorMeters, magmaDisplacementMeters,
                magmaMatter.authoritativeMoltenPlate ? 1 : 0);
    return passed;
}

[[nodiscard]] inline bool checkPerformancePlanningAndCache() {
    const auto explorer = makeMidLatitudeVolumetricExplorer();
    const auto planet = buildSyntheticVolumetricPlanet(explorer, SyntheticVolumetricPlanetConfiguration{
                                                                     .baseElevationMeters = 120.0,
                                                                     .eastSlopeGradient = 0.72,
                                                                     .coarseSiliciclasticMeters = 200.0f,
                                                                     .fineSiliciclasticMeters = 120.0f,
                                                                     .lithificationFraction = 0.85f,
                                                                     .brittleDamage = 0.35f,
                                                                     .soilThicknessMeters = 0.45f,
                                                                 });

    // 1. Measure O(1) pure-air / pure-solid slab culling across 1,000 culled vertical bricks.
    const VolumetricTerrainColumnGrid hoistedGrid =
        sampleVolumetricTerrainColumnGrid(explorer, *planet, testEarthRadiusMeters, 0, 0, 4U);
    const VolumetricTerrainElevationRange activeRange = computeActiveVolumetricBrickElevationRange(hoistedGrid);
    const auto cullStart = std::chrono::steady_clock::now();
    std::uint32_t culledEmptyCount = 0U;
    for (std::int32_t iteration = 0; iteration < 1'000; ++iteration) {
        const VolumetricTerrainBrickKey airKey{
            .originEastMeters = 0,
            .originElevationMeters = activeRange.maximumBrickOriginElevationMeters + 16 + (iteration % 32) * 4,
            .originSouthMeters = 0,
            .brickEdgeMeters = 4U,
        };
        const VolumetricTerrainBrickMesh culledMesh = buildVolumetricTerrainBrickMesh(hoistedGrid, airKey);
        if (culledMesh.valid && culledMesh.empty) {
            ++culledEmptyCount;
        }
    }
    const double cullMillisecondsPerBrick =
        std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - cullStart).count() / 1'000.0;

    // 2. Measure average LOD0 16^3 brick bake time on active surface bricks (excluding non-intersecting vertical
    // slabs).
    std::vector<VolumetricTerrainBrickKey> nonEmptyActiveKeys;
    for (const VolumetricTerrainBrickKey& key : planVolumetricTerrainBricksFromColumnGrid(hoistedGrid)) {
        if (!buildVolumetricTerrainBrickMesh(hoistedGrid, key).empty) {
            nonEmptyActiveKeys.push_back(key);
        }
    }
    constexpr int benchmarkRounds = 16;
    std::size_t bakedActiveBricks = 0U;
    std::size_t totalTriangles = 0U;
    const auto bakeStart = std::chrono::steady_clock::now();
    for (int round = 0; round < benchmarkRounds; ++round) {
        for (const VolumetricTerrainBrickKey& key : nonEmptyActiveKeys) {
            const VolumetricTerrainBrickMesh mesh = buildVolumetricTerrainBrickMesh(hoistedGrid, key);
            if (!mesh.empty) {
                ++bakedActiveBricks;
                totalTriangles += mesh.triangleIndices.size() / 3U;
            }
        }
    }
    const double averageBakeMilliseconds =
        bakedActiveBricks > 0U
            ? std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - bakeStart).count() /
                  static_cast<double>(bakedActiveBricks)
            : 999.0;

    // 3. Verify balanced quadtree planning, local WALK collision selection, WorkQueue caching & revision invalidation.
    surfaceExplorer::SurfaceChunkStream chunkStream{};
    surfaceExplorer::updateSurfaceChunkStream(chunkStream, {0.0, 0.0}, 2.0);
    const std::vector<VolumetricTerrainBrickKey> plannedBricks =
        planVolumetricTerrainBricks(explorer, *planet, testEarthRadiusMeters, chunkStream, {0.0, 0.0});
    const double playerElevationMeters =
        0.5 * (hoistedGrid.minimumSolidBedElevationMeters + hoistedGrid.maximumSolidBedElevationMeters);
    const std::vector<VolumetricTerrainBrickKey> collisionBricks =
        selectVolumetricCollisionBricks(plannedBricks, {0.0, playerElevationMeters, 0.0}, 16.0);
    if (plannedBricks.empty() || collisionBricks.empty()) {
        std::printf("[volumetric-terrain] FAIL perf-plan-cache planned=%zu collision=%zu playerY=%.2f\n",
                    plannedBricks.size(), collisionBricks.size(), playerElevationMeters);
        return false;
    }

    core::WorkQueue workerQueue{2U};
    VolumetricTerrainBrickCache cache{64U};
    VolumetricTerrainCacheRevision revision{1U, 1U, 1U};
    std::size_t remainingUnbuilt = 0U;
    const std::size_t requestedCount = std::min<std::size_t>(collisionBricks.size(), 12U);
    const auto firstFrame =
        cache.requestVisibleBricks(explorer, *planet, testEarthRadiusMeters, revision,
                                   std::span<const VolumetricTerrainBrickKey>{collisionBricks.data(), requestedCount},
                                   &workerQueue, 6U, &remainingUnbuilt);
    const std::size_t residentAfterFirst = cache.residentBrickCount();
    const auto secondFrame =
        cache.requestVisibleBricks(explorer, *planet, testEarthRadiusMeters, revision,
                                   std::span<const VolumetricTerrainBrickKey>{collisionBricks.data(), requestedCount},
                                   &workerQueue, 12U, &remainingUnbuilt);
    const bool cachedAllAfterSecond = remainingUnbuilt == 0U && cache.residentBrickCount() == requestedCount;

    VolumetricTerrainCacheRevision bumpedRevision = revision;
    bumpedRevision.chartReanchorEpoch = 2U;
    static_cast<void>(cache.requestVisibleBricks(explorer, *planet, testEarthRadiusMeters, bumpedRevision,
                                                 std::span<const VolumetricTerrainBrickKey>{collisionBricks.data(), 1U},
                                                 nullptr, 1U, nullptr));
    const bool invalidatedOnEpochBump = cache.residentBrickCount() == 1U;

    // Active single-slab 5-pass 3D VolumeStack bricks (2,200+ tris on 1T) budget < 6.0 ms; non-VolumeStack < 0.50 ms.
    const double brickBakeBudgetMilliseconds = hoistedGrid.hasActiveGeologicalVolumeStack ? 6.00 : 0.50;
    const bool passed = culledEmptyCount == 1'000U && cullMillisecondsPerBrick < 0.01 && bakedActiveBricks > 0U &&
                        totalTriangles > 0U && averageBakeMilliseconds < brickBakeBudgetMilliseconds &&
                        !plannedBricks.empty() && !collisionBricks.empty() && !firstFrame.empty() &&
                        residentAfterFirst == 6U && !secondFrame.empty() && cachedAllAfterSecond &&
                        invalidatedOnEpochBump;
    std::printf("[volumetric-terrain] perf-plan-cache bakeMs=%.4f cullMs=%.6f activeTris=%zu planned=%zu collision=%zu "
                "firstFrame=%zu resident=%zu secondFrame=%zu cachedAll=%d cacheInvalidated=%d pass=%d\n",
                averageBakeMilliseconds, cullMillisecondsPerBrick, totalTriangles / benchmarkRounds,
                plannedBricks.size(), collisionBricks.size(), firstFrame.size(), residentAfterFirst, secondFrame.size(),
                cachedAllAfterSecond ? 1 : 0, invalidatedOnEpochBump ? 1 : 0, passed ? 1 : 0);
    return passed;
}

} // namespace derivean::engine::test::volumetricBenchmarks
