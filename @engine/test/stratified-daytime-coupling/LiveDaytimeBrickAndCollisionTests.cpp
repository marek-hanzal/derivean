#include "stratified-daytime-coupling/DaytimeCouplingTestFixtures.hpp"
#include "stratified-daytime-coupling/StratifiedDaytimeCouplingTests.hpp"

#include "seismic-mechanics/schema/LiveSeismicSystem.hpp"
#include "stratified-continuum/fn/BuildDefaultStratifiedCatalog.hpp"
#include "stratified-continuum/fn/CompileRegionalStratifiedMatterVolume.hpp"
#include "stratified-continuum/fn/StratifiedVolumeOperations.hpp"
#include "stratified-continuum/service/StratifiedMatterVolumeTileCache.hpp"
#include "stratified-daytime-coupling/fn/AdvanceLiveStratifiedDaytimeSession.hpp"
#include "surface-chart/fn/TerrainChart.hpp"
#include "surface-explorer/constant/SurfaceExplorerSettings.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-player-collision/service/SurfacePlayerCollision.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"
#include "surface-volumetric-terrain/VolumetricTerrainTestFixtures.hpp"
#include "surface-volumetric-terrain/schema/VolumetricTerrainBrickKey.hpp"
#include "surface-volumetric-terrain/schema/VolumetricTerrainCacheRevision.hpp"
#include "surface-volumetric-terrain/service/VolumetricTerrainBrickCache.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <glm/geometric.hpp>
#include <memory>
#include <vector>

namespace derivean::engine::test {
namespace {

using namespace derivean::engine::stratifiedContinuum;
using namespace derivean::engine::stratifiedDaytimeCoupling;
using namespace derivean::engine::surfaceExplorer;
using namespace derivean::engine::surfaceFlowPatch;
using namespace derivean::engine::surfaceVolumetricTerrain;
using namespace derivean::engine::test::daytimeCouplingFixture;
using namespace derivean::engine::test::volumetricFixtures;

[[nodiscard]] LocalSurfaceFlowPatch buildChannelStreamPatch(const SurfaceExplorer& explorer, double radiusMeters) {
    LocalSurfaceFlowPatch patch = buildSphereAnchoredWaterPatch(explorer, radiusMeters, 32U, 2.0, 12.0, 99U);
    for (std::uint32_t southIndex = 0U; southIndex < 32U; ++southIndex) {
        for (std::uint32_t eastIndex = 0U; eastIndex < 32U; ++eastIndex) {
            const double offsetEastMeters = -32.0 + (static_cast<double>(eastIndex) + 0.5) * 2.0;
            if (offsetEastMeters >= -6.0 && offsetEastMeters <= 6.0) {
                auto& cell = patch.state.cells[static_cast<std::size_t>(southIndex) * 32U + eastIndex];
                cell.bedElevationMeters = 2.0;
                cell.mobileDepthMeters = 0.8;
            }
        }
    }
    patch.hasActiveMobileFlow = true;
    return patch;
}

} // namespace

bool checkLiveDaytimeBrickAndCollisionTests() {
    SurfaceExplorer explorer = makeMidLatitudeVolumetricExplorer();
    static_cast<void>(alignTerrainChart(explorer, testEarthRadiusMeters));
    const auto planetary = buildSyntheticVolumetricPlanet(explorer, SyntheticVolumetricPlanetConfiguration{
                                                                        .baseElevationMeters = 4.0,
                                                                        .eastSlopeGradient = 0.0,
                                                                        .soilThicknessMeters = 0.5F,
                                                                    });
    StratifiedContinuumMaterialCatalog catalog = buildDefaultStratifiedContinuumCatalog();
    SolidMatrixPropertyRow& deckRow = catalog.solidMaterialRows[permeableGranularSolidRowIndex];
    deckRow.uncementedTensileStrengthMegapascals = 0.0;
    deckRow.cementedTensileStrengthMegapascals = 2.60;
    deckRow.shearToTensileStrengthRatio = 4.0;
    const std::array<double, maximumReactiveSoluteSpeciesCount> zeroSolutes{};

    constexpr std::uint32_t sideColumns = 128U;
    std::vector<std::vector<StratifiedColumnSpan>> columns(static_cast<std::size_t>(sideColumns) * sideColumns);
    for (std::uint32_t northIndex = 0U; northIndex < sideColumns; ++northIndex) {
        const double localNorth = -64.0 + (static_cast<double>(northIndex) + 0.5);
        for (std::uint32_t eastIndex = 0U; eastIndex < sideColumns; ++eastIndex) {
            const double localEast = -64.0 + (static_cast<double>(eastIndex) + 0.5);
            auto& spans = columns[static_cast<std::size_t>(northIndex) * sideColumns + eastIndex];
            const bool insideChannel = localEast >= -5.0 && localEast <= 5.0;
            const bool insideArch = insideChannel && localNorth >= -5.0 && localNorth <= 5.0;
            spans.push_back(makeStratifiedColumnSpan(0.0, insideChannel ? 2.0 : 12.0, fracturedCrystallineSolidRowIndex,
                                                     0.04, 0.96, 0.0, 293.15, aqueousCarrierFluidRowIndex, 0.0,
                                                     zeroSolutes, catalog));
            if (insideArch) {
                spans.push_back(makeStratifiedColumnSpan(10.0, 12.0, permeableGranularSolidRowIndex, 0.22, 0.50, 0.0,
                                                         293.15, aqueousCarrierFluidRowIndex, 0.0, zeroSolutes,
                                                         catalog));
            }
        }
    }
    StratifiedMatterVolume volume = buildStratifiedVolumeFromColumnSpans(sideColumns, sideColumns, 1.0, -64.0, -64.0,
                                                                         0.0, std::move(columns), catalog);
    auto tileCache = std::make_shared<StratifiedMatterVolumeTileCache>(4U);
    tileCache->registerMutableTile(buildExplicitStratifiedMatterVolumeTile(
        StratifiedMatterVolumeTileKey{explicitStratifiedTileCubeFaceIndex, 400U, 400U}, explorer.up, explorer.east,
        -explorer.south, testEarthRadiusMeters, 0.0, catalog, std::move(volume)));

    const SurfaceRelief relief{
        .planetaryCells = planetary,
        .stratifiedContinuumCache = tileCache,
        .sourceRunIdentity = 99U,
        .sourceMatterRevision = 1U,
        .baseRevision = 1U,
    };
    LocalSurfaceFlowPatch streamPatch = buildChannelStreamPatch(explorer, testEarthRadiusMeters);
    const std::size_t centerFlowCellIndex = 16U * 32U + 16U;

    const VolumetricTerrainBrickKey archDeckKey{-2, 8, -2, 4U, 0U};
    const VolumetricTerrainBrickKey valleyTalusKey{-2, 4, -2, 4U, 0U};
    const VolumetricTerrainBrickKey valleyFloorKey{-2, 0, -2, 4U, 0U};
    const VolumetricTerrainBrickKey untouchedCornerKey{40, 8, -44, 4U, 0U};
    const std::array<VolumetricTerrainBrickKey, 4U> watchedKeys{archDeckKey, valleyTalusKey, valleyFloorKey,
                                                                untouchedCornerKey};

    core::WorkQueue workQueue{4U};
    VolumetricTerrainBrickCache brickCache{64U};
    const VolumetricTerrainCacheRevision revisionBefore = buildVolumetricTerrainCacheRevision(relief, 1U);
    static_cast<void>(brickCache.requestVisibleBricks(explorer, *planetary, testEarthRadiusMeters, revisionBefore,
                                                      watchedKeys, &workQueue, 4U, nullptr, &relief));
    const auto archBefore = brickCache.findResidentBrick(archDeckKey);
    const auto talusAirBefore = brickCache.findResidentBrick(valleyTalusKey);
    const auto untouchedBefore = brickCache.findResidentBrick(untouchedCornerKey);
    if (!archBefore || archBefore->empty || (talusAirBefore && !talusAirBefore->empty) || !untouchedBefore ||
        untouchedBefore->empty) {
        std::printf("stratifiedDaytimeCoupling FAIL: initial arch/air/corner brick state invalid\n");
        return false;
    }

    const auto readFeetElevation = [&](const SurfaceExplorer& subject) noexcept {
        return readSurfaceExplorerGroundElevationMeters(subject, testEarthRadiusMeters, &relief) +
               subject.altitudeMeters;
    };

    SurfacePlayerCollision playerCollision{};
    SurfaceExplorer walker = explorer;
    walker.flying = false;
    walker.chartMeters = {0.0, 0.0};
    walker.altitudeMeters = 12.10 - readSurfaceExplorerGroundElevationMeters(walker, testEarthRadiusMeters, &relief);
    for (int step = 0; step < 30; ++step) {
        advanceSurfaceExplorer(playerCollision, walker, SurfaceMotion{}, testEarthRadiusMeters, 9.81,
                               maximumSurfaceAltitudeMeters, 1.0 / 60.0, &relief);
    }
    const double feetElevationOnIntactArchMeters = readFeetElevation(walker);
    if (!walker.grounded || std::abs(feetElevationOnIntactArchMeters - 12.0) > 0.35) {
        std::printf("stratifiedDaytimeCoupling FAIL: Jolt walker did not stand on intact 12 m arch (grounded=%d "
                    "feet=%.2f)\n",
                    static_cast<int>(walker.grounded), feetElevationOnIntactArchMeters);
        return false;
    }

    seismicMechanics::LiveSeismicSystem seismicSystem{};
    seismicSystem.currentTimestamp =
        liveSurfaceTime::ExactLiveSurfaceTimestamp{.wholeSeconds = 12, .fractionalSeconds = 0.25};
    seismicMechanics::SeismicWaveEvent wave{};
    wave.eventIdentifier = 9101U;
    wave.originTimestamp = liveSurfaceTime::ExactLiveSurfaceTimestamp{.wholeSeconds = 12, .fractionalSeconds = 0.0};
    wave.epicenterDirectionUnit = explorer.up;
    wave.planetRadiusMeters = testEarthRadiusMeters;
    wave.hypocenterDepthMeters = 12.0;
    wave.faultLengthMeters = 40.0;
    wave.seismicMomentNewtonMeters = 3.5e15;
    wave.momentMagnitude = 4.3;
    seismicSystem.activeWaves.push_back(wave);

    StratifiedDaytimeSessionState sessionState{};
    const LiveStratifiedDaytimeStepInputs inputs{
        .relief = &relief,
        .observerDirectionUnit = explorer.up,
        .planetRadiusMeters = testEarthRadiusMeters,
        .surfaceGravityMetersPerSecondSquared = 9.80665,
        .stepDeltaSeconds = 0.5,
        .activeSurfaceFlowPatch = &streamPatch,
        .liveSeismicSystem = &seismicSystem,
        .ensureNearFieldTiles = false,
        .workQueue = &workQueue,
    };

    const auto sessionStart = std::chrono::steady_clock::now();
    const LiveStratifiedDaytimeStepOutcome outcome = advanceLiveStratifiedDaytimeSession(sessionState, inputs);
    const auto brickStart = std::chrono::steady_clock::now();
    const VolumetricTerrainCacheRevision revisionAfter = buildVolumetricTerrainCacheRevision(relief, 1U);
    bool fullCacheCleared = false;
    const auto evictedKeys =
        brickCache.synchronizeRevision(explorer, testEarthRadiusMeters, revisionAfter, &relief, &fullCacheCleared);
    static_cast<void>(brickCache.requestVisibleBricks(explorer, *planetary, testEarthRadiusMeters, revisionAfter,
                                                      watchedKeys, &workQueue, 4U, nullptr, &relief));
    const auto joltStart = std::chrono::steady_clock::now();
    advanceSurfaceExplorer(playerCollision, walker, SurfaceMotion{}, testEarthRadiusMeters, 9.81,
                           maximumSurfaceAltitudeMeters, 1.0 / 60.0, &relief);
    const auto doneTime = std::chrono::steady_clock::now();
    const double sessionMilliseconds = std::chrono::duration<double, std::milli>(brickStart - sessionStart).count();
    const double brickRebuildMilliseconds = std::chrono::duration<double, std::milli>(joltStart - brickStart).count();
    const double joltRefreshMilliseconds = std::chrono::duration<double, std::milli>(doneTime - joltStart).count();

    const bool archEvicted = std::find(evictedKeys.begin(), evictedKeys.end(), archDeckKey) != evictedKeys.end();
    const bool talusEvicted = std::find(evictedKeys.begin(), evictedKeys.end(), valleyTalusKey) != evictedKeys.end();
    const bool floorEvicted = std::find(evictedKeys.begin(), evictedKeys.end(), valleyFloorKey) != evictedKeys.end();
    const bool cornerEvicted =
        std::find(evictedKeys.begin(), evictedKeys.end(), untouchedCornerKey) != evictedKeys.end();
    const auto archAfter = brickCache.findResidentBrick(archDeckKey);
    const auto talusAfter = brickCache.findResidentBrick(valleyTalusKey);
    const auto untouchedAfter = brickCache.findResidentBrick(untouchedCornerKey);

    for (int step = 0; step < 120; ++step) {
        advanceSurfaceExplorer(playerCollision, walker, SurfaceMotion{}, testEarthRadiusMeters, 9.81,
                               maximumSurfaceAltitudeMeters, 1.0 / 60.0, &relief);
    }
    const double feetElevationAfterCollapseMeters = readFeetElevation(walker);
    const double updatedChannelBedMeters = streamPatch.state.cells[centerFlowCellIndex].bedElevationMeters;

    const double frameBudgetMilliseconds = daytimeCouplingFrameBudgetMilliseconds();
    if (!outcome.allTileStepsAccepted || !outcome.anyTileMutated || outcome.totalCoseismicCollapsedSpanCount == 0U ||
        !outcome.surfaceFlowModified || fullCacheCleared || !archEvicted || !talusEvicted || !floorEvicted ||
        cornerEvicted || untouchedAfter != untouchedBefore || (archAfter && !archAfter->empty) || !talusAfter ||
        talusAfter->empty || !walker.grounded ||
        !(feetElevationAfterCollapseMeters < 7.0 && feetElevationAfterCollapseMeters > 3.5) ||
        !(updatedChannelBedMeters > 4.0) || !(sessionMilliseconds < frameBudgetMilliseconds) ||
        !(brickRebuildMilliseconds < frameBudgetMilliseconds)) {
        std::printf("stratifiedDaytimeCoupling FAIL: selective brick+Jolt (mutated=%d collapse=%llu fullClear=%d "
                    "evict=%d/%d/%d/%d sameCorner=%d archEmpty=%d talusSolid=%d grounded=%d feetAfter=%.2f "
                    "bedAfter=%.2f session=%.3fms brick=%.3fms jolt=%.3fms)\n",
                    static_cast<int>(outcome.anyTileMutated),
                    static_cast<unsigned long long>(outcome.totalCoseismicCollapsedSpanCount),
                    static_cast<int>(fullCacheCleared), static_cast<int>(archEvicted), static_cast<int>(talusEvicted),
                    static_cast<int>(floorEvicted), static_cast<int>(cornerEvicted),
                    static_cast<int>(untouchedAfter == untouchedBefore),
                    static_cast<int>(!archAfter || archAfter->empty),
                    static_cast<int>(talusAfter && !talusAfter->empty), static_cast<int>(walker.grounded),
                    feetElevationAfterCollapseMeters, updatedChannelBedMeters, sessionMilliseconds,
                    brickRebuildMilliseconds, joltRefreshMilliseconds);
        return false;
    }
    std::printf("  stratifiedDaytimeCoupling liveBrickJolt | session=%.3fms brickRebuild=%.3fms joltRefresh=%.3fms "
                "evicted=%zu/%zu feet=%.2f->%.2fm bed=2.00->%.2fm\n",
                sessionMilliseconds, brickRebuildMilliseconds, joltRefreshMilliseconds, evictedKeys.size(),
                watchedKeys.size(), feetElevationOnIntactArchMeters, feetElevationAfterCollapseMeters,
                updatedChannelBedMeters);
    return true;
}

} // namespace derivean::engine::test
