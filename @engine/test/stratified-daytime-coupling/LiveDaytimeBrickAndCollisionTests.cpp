#include "stratified-daytime-coupling/DaytimeCouplingTestFixtures.hpp"
#include "stratified-daytime-coupling/StratifiedDaytimeCouplingTests.hpp"

#include "seismic-mechanics/schema/LiveSeismicSystem.hpp"
#include "stratified-continuum/fn/BuildDefaultStratifiedCatalog.hpp"
#include "stratified-continuum/fn/CompileRegionalStratifiedMatterVolume.hpp"
#include "stratified-continuum/fn/StratifiedVolumeOperations.hpp"
#include "stratified-continuum/service/StratifiedMatterVolumeTileCache.hpp"
#include "stratified-daytime-coupling/constant/StratifiedDaytimeCouplingConstants.hpp"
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

[[nodiscard]] std::shared_ptr<StratifiedMatterVolumeTileCache> buildArchChannelTileCache(
    const SurfaceExplorer& explorer, double radiusMeters) {
    StratifiedContinuumMaterialCatalog catalog = buildDefaultStratifiedContinuumCatalog();
    SolidMatrixPropertyRow& deckRow = catalog.solidMaterialRows[coarseSiliciclasticEndMemberSolidRowIndex];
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
            spans.push_back(makeStratifiedColumnSpan(0.0, insideChannel ? 2.0 : 12.0,
                                                     maficSilicateEndMemberSolidRowIndex, 0.04, 0.96, 0.0, 293.15,
                                                     aqueousCarrierFluidRowIndex, 0.0, zeroSolutes, catalog));
            if (insideChannel && localNorth >= -5.0 && localNorth <= 5.0) {
                spans.push_back(makeStratifiedColumnSpan(10.0, 12.0, coarseSiliciclasticEndMemberSolidRowIndex, 0.22,
                                                         0.50, 0.0, 293.15, aqueousCarrierFluidRowIndex, 0.0,
                                                         zeroSolutes, catalog));
            }
        }
    }
    auto tileCache = std::make_shared<StratifiedMatterVolumeTileCache>(4U);
    tileCache->registerMutableTile(buildExplicitStratifiedMatterVolumeTile(
        StratifiedMatterVolumeTileKey{explicitStratifiedTileCubeFaceIndex, 400U, 400U}, explorer.up, explorer.east,
        -explorer.south, radiusMeters, 0.0, catalog,
        buildStratifiedVolumeFromColumnSpans(sideColumns, sideColumns, 1.0, -64.0, -64.0, 0.0, std::move(columns),
                                             catalog)));
    return tileCache;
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
    const auto tileCache = buildArchChannelTileCache(explorer, testEarthRadiusMeters);
    const SurfaceRelief relief{
        .planetaryCells = planetary,
        .stratifiedContinuumCache = tileCache,
        .sourceRunIdentity = 99U,
        .sourceMatterRevision = 1U,
        .baseRevision = 1U,
    };
    LocalSurfaceFlowPatch streamPatch = buildChannelStreamPatch(explorer, testEarthRadiusMeters);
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
        return false;
    }
    SurfacePlayerCollision onArchCollision{};
    SurfacePlayerCollision underArchCollision{};
    SurfaceExplorer onArchWalker = explorer;
    onArchWalker.flying = false;
    onArchWalker.chartMeters = {0.0, 0.0};
    const double intactGroundMeters =
        readSurfaceExplorerGroundElevationMeters(onArchWalker, testEarthRadiusMeters, &relief);
    onArchWalker.altitudeMeters = 12.10 - intactGroundMeters;
    SurfaceExplorer underArchWalker = onArchWalker;
    underArchWalker.altitudeMeters = 2.05 - intactGroundMeters;
    underArchWalker.insideSurfaceGap = true;
    for (int step = 0; step < 30; ++step) {
        advanceSurfaceExplorer(onArchCollision, onArchWalker, SurfaceMotion{}, testEarthRadiusMeters, 9.81,
                               maximumSurfaceAltitudeMeters, 1.0 / 60.0, &relief, &workQueue);
        advanceSurfaceExplorer(underArchCollision, underArchWalker, SurfaceMotion{}, testEarthRadiusMeters, 9.81,
                               maximumSurfaceAltitudeMeters, 1.0 / 60.0, &relief, &workQueue);
    }
    const double onArchFeetBefore =
        readSurfaceExplorerFeetElevationMeters(onArchWalker, testEarthRadiusMeters, &relief);
    const double underArchFeetBefore =
        readSurfaceExplorerFeetElevationMeters(underArchWalker, testEarthRadiusMeters, &relief);
    if (!onArchWalker.grounded || std::abs(onArchFeetBefore - 12.0) > 0.35 || !underArchWalker.grounded ||
        std::abs(underArchFeetBefore - 2.0) > 0.35) {
        std::printf("stratifiedDaytimeCoupling FAIL: init walkers on=%.2f/%d under=%.2f/%d\n", onArchFeetBefore,
                    static_cast<int>(onArchWalker.grounded), underArchFeetBefore,
                    static_cast<int>(underArchWalker.grounded));
        return false;
    }
    seismicMechanics::LiveSeismicSystem seismicSystem{};
    seismicSystem.currentTimestamp = {.wholeSeconds = 12, .fractionalSeconds = 0.25};
    seismicMechanics::SeismicWaveEvent wave{};
    wave.eventIdentifier = 9101U;
    wave.originTimestamp = {.wholeSeconds = 12, .fractionalSeconds = 0.0};
    wave.epicenterDirectionUnit = explorer.up;
    wave.planetRadiusMeters = testEarthRadiusMeters;
    wave.hypocenterDepthMeters = 12.0;
    wave.faultLengthMeters = 40.0;
    wave.seismicMomentNewtonMeters = 3.5e15;
    wave.momentMagnitude = 4.3;
    seismicSystem.activeWaves.push_back(wave);

    StratifiedDaytimeSessionState sessionState{};
    const auto sessionStart = std::chrono::steady_clock::now();
    const auto outcome =
        advanceLiveStratifiedDaytimeSession(sessionState, LiveStratifiedDaytimeStepInputs{
                                                              .relief = &relief,
                                                              .observerDirectionUnit = explorer.up,
                                                              .planetRadiusMeters = testEarthRadiusMeters,
                                                              .surfaceGravityMetersPerSecondSquared = 9.80665,
                                                              .stepDeltaSeconds = canonicalDaytimeQuantumSeconds,
                                                              .activeSurfaceFlowPatch = &streamPatch,
                                                              .liveSeismicSystem = &seismicSystem,
                                                              .ensureNearFieldTiles = false,
                                                              .workQueue = &workQueue,
                                                          });
    reconcileSurfaceSupportAfterInPlaceReliefMutation(onArchWalker, testEarthRadiusMeters, relief, onArchFeetBefore);
    reconcileSurfaceSupportAfterInPlaceReliefMutation(underArchWalker, testEarthRadiusMeters, relief,
                                                      underArchFeetBefore);
    const auto brickStart = std::chrono::steady_clock::now();
    const VolumetricTerrainCacheRevision revisionAfter = buildVolumetricTerrainCacheRevision(relief, 1U);
    bool fullCacheCleared = false;
    const auto evictedKeys =
        brickCache.synchronizeRevision(explorer, testEarthRadiusMeters, revisionAfter, &relief, &fullCacheCleared);
    static_cast<void>(brickCache.requestVisibleBricks(explorer, *planetary, testEarthRadiusMeters, revisionAfter,
                                                      watchedKeys, &workQueue, 4U, nullptr, &relief));
    const auto joltStart = std::chrono::steady_clock::now();
    advanceSurfaceExplorer(onArchCollision, onArchWalker, SurfaceMotion{}, testEarthRadiusMeters, 9.81,
                           maximumSurfaceAltitudeMeters, 1.0 / 60.0, &relief, &workQueue);
    const auto doneTime = std::chrono::steady_clock::now();
    const double onArchFeetAfterOneFrame =
        readSurfaceExplorerFeetElevationMeters(onArchWalker, testEarthRadiusMeters, &relief);
    const bool onArchFallingPhysically =
        !onArchWalker.grounded && onArchWalker.radialVelocityMetersPerSecond < 0.0 && onArchFeetAfterOneFrame > 11.5;
    const double sessionMilliseconds = std::chrono::duration<double, std::milli>(brickStart - sessionStart).count();
    const double brickRebuildMilliseconds = std::chrono::duration<double, std::milli>(joltStart - brickStart).count();
    const double joltRefreshMilliseconds = std::chrono::duration<double, std::milli>(doneTime - joltStart).count();
    for (int step = 0; step < 120; ++step) {
        advanceSurfaceExplorer(onArchCollision, onArchWalker, SurfaceMotion{}, testEarthRadiusMeters, 9.81,
                               maximumSurfaceAltitudeMeters, 1.0 / 60.0, &relief, &workQueue);
        advanceSurfaceExplorer(underArchCollision, underArchWalker, SurfaceMotion{}, testEarthRadiusMeters, 9.81,
                               maximumSurfaceAltitudeMeters, 1.0 / 60.0, &relief, &workQueue);
    }
    const double onArchFeetAfterFall =
        readSurfaceExplorerFeetElevationMeters(onArchWalker, testEarthRadiusMeters, &relief);
    const double underArchFeetAfterEscape =
        readSurfaceExplorerFeetElevationMeters(underArchWalker, testEarthRadiusMeters, &relief);
    const double updatedChannelBedMeters = streamPatch.state.cells[16U * 32U + 16U].bedElevationMeters;
    const auto isEvicted = [&](const VolumetricTerrainBrickKey& key) {
        return std::find(evictedKeys.begin(), evictedKeys.end(), key) != evictedKeys.end();
    };
    const auto archAfter = brickCache.findResidentBrick(archDeckKey);
    const auto talusAfter = brickCache.findResidentBrick(valleyTalusKey);
    const auto untouchedAfter = brickCache.findResidentBrick(untouchedCornerKey);
    const double frameBudgetMilliseconds = daytimeCouplingFrameBudgetMilliseconds();
    if (!outcome.allTileStepsAccepted || !outcome.anyTileMutated || outcome.totalCoseismicCollapsedSpanCount == 0U ||
        !outcome.surfaceFlowModified || fullCacheCleared || !isEvicted(archDeckKey) || !isEvicted(valleyTalusKey) ||
        !isEvicted(valleyFloorKey) || isEvicted(untouchedCornerKey) || untouchedAfter != untouchedBefore ||
        (archAfter && !archAfter->empty) || !talusAfter || talusAfter->empty || !onArchFallingPhysically ||
        !onArchWalker.grounded || !(onArchFeetAfterFall < 7.0 && onArchFeetAfterFall > 3.5) ||
        !underArchWalker.grounded || !(underArchFeetAfterEscape < 7.0 && underArchFeetAfterEscape > 3.5) ||
        !(updatedChannelBedMeters > 4.0) || !(sessionMilliseconds < frameBudgetMilliseconds) ||
        !(brickRebuildMilliseconds < frameBudgetMilliseconds) || !(joltRefreshMilliseconds < frameBudgetMilliseconds)) {
        std::printf("stratifiedDaytimeCoupling FAIL: selective brick+Jolt (fall=%d on1f=%.2f onEnd=%.2f/%d "
                    "underEnd=%.2f/%d bed=%.2f session=%.3fms brick=%.3fms jolt=%.3fms budget=%.1fms)\n",
                    static_cast<int>(onArchFallingPhysically), onArchFeetAfterOneFrame, onArchFeetAfterFall,
                    static_cast<int>(onArchWalker.grounded), underArchFeetAfterEscape,
                    static_cast<int>(underArchWalker.grounded), updatedChannelBedMeters, sessionMilliseconds,
                    brickRebuildMilliseconds, joltRefreshMilliseconds, frameBudgetMilliseconds);
        return false;
    }
    std::printf("  stratifiedDaytimeCoupling liveBrickJolt | session=%.3fms brickRebuild=%.3fms joltRefresh=%.3fms "
                "onArch=%.2f->%.2f->%.2fm underArch=%.2f->%.2fm bed=2.00->%.2fm\n",
                sessionMilliseconds, brickRebuildMilliseconds, joltRefreshMilliseconds, onArchFeetBefore,
                onArchFeetAfterOneFrame, onArchFeetAfterFall, underArchFeetBefore, underArchFeetAfterEscape,
                updatedChannelBedMeters);
    return true;
}

} // namespace derivean::engine::test
