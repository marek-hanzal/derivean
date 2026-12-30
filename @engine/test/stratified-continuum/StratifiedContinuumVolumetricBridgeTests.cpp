#include "stratified-continuum/StratifiedContinuumTests.hpp"

#include "stratified-continuum/fn/CompileRegionalStratifiedMatterVolume.hpp"
#include "stratified-continuum/fn/EvaluateStratifiedMatterVolumeTile.hpp"
#include "stratified-continuum/service/StratifiedMatterVolumeTileCache.hpp"
#include "surface-chart/fn/TerrainChart.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"
#include "surface-volumetric-terrain/VolumetricTerrainTestFixtures.hpp"
#include "surface-volumetric-terrain/fn/BuildVolumetricTerrainBrick.hpp"
#include "surface-volumetric-terrain/fn/EvaluateVolumetricTerrainMatter.hpp"
#include "surface-volumetric-terrain/fn/InternalVolumetricColumnPrepare.hpp"
#include "surface-volumetric-terrain/fn/PlanVolumetricTerrainBricks.hpp"
#include "surface-volumetric-terrain/fn/SampleVolumetricTerrainColumn.hpp"
#include "surface-volumetric-terrain/schema/VolumetricTerrainCacheRevision.hpp"
#include "surface-volumetric-terrain/service/VolumetricTerrainBrickCache.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <bit>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <glm/geometric.hpp>
#include <memory>
#include <vector>

namespace derivean::engine::test {
namespace {

using namespace derivean::engine::stratifiedContinuum;
using namespace derivean::engine::surfaceExplorer;
using namespace derivean::engine::surfaceVolumetricTerrain;
using namespace derivean::engine::test::volumetricFixtures;

[[nodiscard]] bool volumesAreBitwiseEqual(const StratifiedMatterVolume& first,
                                          const StratifiedMatterVolume& second) noexcept {
    if (first.columnSpanOffsets != second.columnSpanOffsets || first.spans.size() != second.spans.size()) {
        return false;
    }
    for (std::size_t index = 0U; index < first.spans.size(); ++index) {
        const auto& left = first.spans[index];
        const auto& right = second.spans[index];
        if (left.materialPropertyRowIndex != right.materialPropertyRowIndex ||
            left.carrierFluidPropertyRowIndex != right.carrierFluidPropertyRowIndex ||
            std::bit_cast<std::uint64_t>(left.bottomElevationMeters) !=
                std::bit_cast<std::uint64_t>(right.bottomElevationMeters) ||
            std::bit_cast<std::uint64_t>(left.topElevationMeters) !=
                std::bit_cast<std::uint64_t>(right.topElevationMeters) ||
            std::bit_cast<std::uint64_t>(left.solidMassKilogramsPerSquareMeter) !=
                std::bit_cast<std::uint64_t>(right.solidMassKilogramsPerSquareMeter) ||
            std::bit_cast<std::uint64_t>(left.poreFluid.carrierFluidMassKilogramsPerSquareMeter) !=
                std::bit_cast<std::uint64_t>(right.poreFluid.carrierFluidMassKilogramsPerSquareMeter) ||
            std::bit_cast<std::uint32_t>(left.poreFluid.wetDarkeningReflectanceFactor) !=
                std::bit_cast<std::uint32_t>(right.poreFluid.wetDarkeningReflectanceFactor)) {
            return false;
        }
    }
    return true;
}

bool verifySmoothDippingHillsideHasZeroContourTerraceStairs() {
    SurfaceExplorer explorer = makeMidLatitudeVolumetricExplorer();
    static_cast<void>(alignTerrainChart(explorer, testEarthRadiusMeters));
    const auto hillsidePlanetary = buildSyntheticVolumetricPlanet(explorer, SyntheticVolumetricPlanetConfiguration{
                                                                                .baseElevationMeters = 120.0,
                                                                                .eastSlopeGradient = 0.45,
                                                                                .coarseSiliciclasticMeters = 180.0f,
                                                                                .fineSiliciclasticMeters = 120.0f,
                                                                                .lithificationFraction = 0.85f,
                                                                                .brittleDamage = 0.10f,
                                                                                .soilThicknessMeters = 1.2f,
                                                                            });
    const double tilePitchMeters = computeStratifiedTileNominalPitchMeters(32.0, 4.0);
    const StratifiedMatterVolumeTileKey tileKey =
        locateStratifiedContinuumTileKey(explorer.up, testEarthRadiusMeters, tilePitchMeters);
    core::WorkQueue singleQueue{1U};
    core::WorkQueue quadQueue{4U};
    StratifiedTileCompilationParameters singleParameters{
        .columnCountEast = 32U,
        .columnCountNorth = 32U,
        .columnSpacingMeters = 1.0,
        .edgeBlendMarginMeters = 4.0,
        .initialEvolutionStepCount = 1U,
        .workQueue = &singleQueue,
    };
    StratifiedTileCompilationParameters quadParameters = singleParameters;
    quadParameters.workQueue = &quadQueue;

    const auto singleTile =
        compileRegionalStratifiedMatterVolumeTile(*hillsidePlanetary, tileKey, testEarthRadiusMeters, singleParameters);
    const auto quadTile =
        compileRegionalStratifiedMatterVolumeTile(*hillsidePlanetary, tileKey, testEarthRadiusMeters, quadParameters);
    if (!(singleTile && quadTile && singleTile->active && !singleTile->hasMultiSpanAirGaps &&
          volumesAreBitwiseEqual(singleTile->volume, quadTile->volume))) {
        std::printf("stratifiedContinuum FAIL: smooth hillside compilation or 1T==4T mismatch\n");
        return false;
    }

    auto cache = std::make_shared<StratifiedMatterVolumeTileCache>();
    cache->registerMutableTile(quadTile);
    const SurfaceRelief relief{
        .planetaryCells = hillsidePlanetary,
        .stratifiedContinuumCache = cache,
        .baseRevision = 1U,
        .revision = 1U,
    };

    // P0.5 contract: on active VolumeStack hillsides, an unmutated regional tile must not override VolumeStack SDF;
    // once explicitly live-mutated, the stratified continuum tile seamlessly blends without contour stair-stepping.
    {
        std::uint32_t probeHint = invalidDelaunayTriangleHint;
        const VolumetricTerrainColumnContext probeColumn =
            sampleVolumetricTerrainColumn(explorer, *hillsidePlanetary, testEarthRadiusMeters, {0.0, 0.0}, probeHint,
                                          0.25, 1.0, nullptr, nullptr, &relief, true);
        const auto probeStack = prepareVolumetricGeologicalColumnStack(probeColumn, nullptr);
        const auto probePrepared = surfaceVolumetricTerrain::detail::prepareVolumetricColumn(
            probeColumn, probeColumn.hasGeologicalStackRecipe ? &probeStack.columnStack : nullptr);
        if (probeColumn.hasGeologicalStackRecipe && probePrepared.stratifiedContinuumTileCount != 0U) {
            std::printf("stratifiedContinuum FAIL: P0.5 unmutated regional tile leaked onto active VolumeStack\n");
            return false;
        }
    }
    static_cast<void>(cache->mutateResidentTile(quadTile->key, [](StratifiedMatterVolumeTile&) {
    }));

    // Sample 32 sub-cell positions (0.25 m step = 8 m span) across the compiled dipping slope and verify:
    // (1) legacy 1D wave-table contour embossing is 0.0, (2) zero contour stair-stepping oscillations,
    // (3) strictly monotonic smooth slope matching the underlying linear elevation gradient.
    std::vector<double> sampledSurfaceElevations;
    sampledSurfaceElevations.reserve(32U);
    std::uint32_t hint = invalidDelaunayTriangleHint;
    for (int sampleIndex = 0; sampleIndex < 32; ++sampleIndex) {
        const double eastMeters = -4.0 + static_cast<double>(sampleIndex) * 0.25;
        const VolumetricTerrainColumnContext column =
            sampleVolumetricTerrainColumn(explorer, *hillsidePlanetary, testEarthRadiusMeters, {eastMeters, 0.0}, hint,
                                          0.25, 1.0, nullptr, nullptr, &relief, true);
        const surfaceVolumetricTerrain::detail::PreparedVolumetricColumn prepared =
            surfaceVolumetricTerrain::detail::prepareVolumetricColumn(column);
        if (prepared.stratifiedContinuumTileCount == 0U) {
            std::printf("stratifiedContinuum FAIL: authoritative stratified tile not attached\n");
            return false;
        }
        double lowElevation = column.solidBedElevationMeters - 6.0;
        double highElevation = column.solidBedElevationMeters + 6.0;
        for (int iteration = 0; iteration < 24; ++iteration) {
            const double middle = 0.5 * (lowElevation + highElevation);
            if (evaluateVolumetricTerrainSignedDistanceMeters(column, {eastMeters, middle, 0.0}) <= 0.0) {
                lowElevation = middle;
            } else {
                highElevation = middle;
            }
        }
        sampledSurfaceElevations.push_back(0.5 * (lowElevation + highElevation));
    }

    const double firstElevation = sampledSurfaceElevations.front();
    const double lastElevation = sampledSurfaceElevations.back();
    double maximumLinearDeviationMeters = 0.0;
    for (std::size_t index = 1U; index < sampledSurfaceElevations.size(); ++index) {
        const double stepDelta = sampledSurfaceElevations[index] - sampledSurfaceElevations[index - 1U];
        if (!(stepDelta > 0.05 && stepDelta < 0.20)) {
            std::printf("stratifiedContinuum FAIL: contour stair-stepping detected (index=%zu delta=%.4f m)\n", index,
                        stepDelta);
            return false;
        }
        const double linearFraction =
            static_cast<double>(index) / static_cast<double>(sampledSurfaceElevations.size() - 1U);
        const double expectedLinearElevation = firstElevation + linearFraction * (lastElevation - firstElevation);
        maximumLinearDeviationMeters =
            std::max(maximumLinearDeviationMeters, std::abs(sampledSurfaceElevations[index] - expectedLinearElevation));
    }
    if (!(maximumLinearDeviationMeters < 0.04)) {
        std::printf("stratifiedContinuum FAIL: slope linear deviation %.4f m >= 0.04 m\n",
                    maximumLinearDeviationMeters);
        return false;
    }
    return true;
}

bool verifyCompiledOutcropBrickMaterialAndSelectiveCacheEviction() {
    SurfaceExplorer explorer = makeMidLatitudeVolumetricExplorer();
    static_cast<void>(alignTerrainChart(explorer, testEarthRadiusMeters));
    const auto escarpmentPlanetary = buildSyntheticVolumetricPlanet(explorer, SyntheticVolumetricPlanetConfiguration{
                                                                                  .baseElevationMeters = 120.0,
                                                                                  .eastSlopeGradient = 0.85,
                                                                                  .coarseSiliciclasticMeters = 240.0f,
                                                                                  .fineSiliciclasticMeters = 110.0f,
                                                                                  .lithificationFraction = 0.82f,
                                                                                  .brittleDamage = 0.78f,
                                                                                  .soilThicknessMeters = 0.0f,
                                                                              });
    auto cache = std::make_shared<StratifiedMatterVolumeTileCache>();
    core::WorkQueue workQueue{4U};
    const StratifiedTileCompilationParameters compilationParameters{
        .columnCountEast = 32U,
        .columnCountNorth = 32U,
        .columnSpacingMeters = 1.0,
        .edgeBlendMarginMeters = 3.0,
        .initialEvolutionStepCount = 1U,
        .workQueue = &workQueue,
    };
    const auto compiledTile =
        cache->acquireOrCompileTile(*escarpmentPlanetary, explorer.up, testEarthRadiusMeters, compilationParameters);
    if (!compiledTile || !compiledTile->active || cache->mutationRevision() < 1U) {
        std::printf("stratifiedContinuum FAIL: outcrop compilation via StratifiedMatterVolumeTileCache\n");
        return false;
    }

    const SurfaceRelief relief{
        .planetaryCells = escarpmentPlanetary,
        .stratifiedContinuumCache = cache,
        .baseRevision = 1U,
        .revision = 1U,
    };
    VolumetricTerrainBrickCache brickCache{64U};
    const VolumetricTerrainCacheRevision revisionBefore = buildVolumetricTerrainCacheRevision(relief, 1U);
    const VolumetricTerrainColumnGrid escarpmentGrid =
        sampleVolumetricTerrainColumnGrid(explorer, *escarpmentPlanetary, testEarthRadiusMeters, 0, 0, 4U, &relief);
    VolumetricTerrainBrickKey overlappingKey{
        .originEastMeters = 0,
        .originElevationMeters = 120,
        .originSouthMeters = 0,
        .brickEdgeMeters = 4U,
    };
    for (const VolumetricTerrainBrickKey& candidateKey : planVolumetricTerrainBricksFromColumnGrid(escarpmentGrid)) {
        if (!buildVolumetricTerrainBrickMesh(escarpmentGrid, candidateKey).empty) {
            overlappingKey = candidateKey;
            break;
        }
    }
    const VolumetricTerrainBrickKey distantKey{
        .originEastMeters = 160,
        .originElevationMeters = 256,
        .originSouthMeters = 160,
        .brickEdgeMeters = 4U,
    };
    const auto overlappingBrick = brickCache.acquireBrickSynchronously(
        explorer, *escarpmentPlanetary, testEarthRadiusMeters, revisionBefore, overlappingKey, &relief);
    static_cast<void>(brickCache.acquireBrickSynchronously(explorer, *escarpmentPlanetary, testEarthRadiusMeters,
                                                           revisionBefore, distantKey, &relief));
    if (!overlappingBrick || !overlappingBrick->valid || overlappingBrick->empty) {
        std::printf("stratifiedContinuum FAIL: compiled outcrop Dual Contouring brick empty\n");
        return false;
    }

    const std::uint64_t revisionBeforeMutation = cache->mutationRevision();
    const bool mutated = cache->mutateResidentTile(compiledTile->key, [](StratifiedMatterVolumeTile& tile) {
        if (!tile.volume.spans.empty()) {
            tile.volume.spans.front().temperatureKelvin += 2.0;
        }
    });
    const VolumetricTerrainCacheRevision revisionAfter = buildVolumetricTerrainCacheRevision(relief, 1U);
    bool fullCacheCleared = false;
    const auto evictedKeys =
        brickCache.synchronizeRevision(explorer, testEarthRadiusMeters, revisionAfter, &relief, &fullCacheCleared);
    const bool overlappingEvicted =
        std::find(evictedKeys.begin(), evictedKeys.end(), overlappingKey) != evictedKeys.end();
    const bool distantStillResident = brickCache.findResidentBrick(distantKey) != nullptr;
    if (!(mutated && cache->mutationRevision() == revisionBeforeMutation + 1U && !fullCacheCleared &&
          overlappingEvicted && distantStillResident)) {
        std::printf("stratifiedContinuum FAIL: selective brick eviction (mut=%d fullClear=%d ov=%d dist=%d)\n",
                    static_cast<int>(mutated), static_cast<int>(fullCacheCleared), static_cast<int>(overlappingEvicted),
                    static_cast<int>(distantStillResident));
        return false;
    }
    return true;
}

} // namespace

bool checkStratifiedContinuumVolumetricBridge() {
    return verifySmoothDippingHillsideHasZeroContourTerraceStairs() &&
           verifyCompiledOutcropBrickMaterialAndSelectiveCacheEviction();
}

} // namespace derivean::engine::test
