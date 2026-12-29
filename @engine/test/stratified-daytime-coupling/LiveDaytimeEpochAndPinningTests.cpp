#include "stratified-daytime-coupling/DaytimeCouplingTestFixtures.hpp"
#include "stratified-daytime-coupling/StratifiedDaytimeCouplingTests.hpp"

#include "planet-run/schema/PlanetModel.hpp"
#include "stratified-continuum/fn/BuildDefaultStratifiedCatalog.hpp"
#include "stratified-continuum/fn/CompileRegionalStratifiedMatterVolume.hpp"
#include "stratified-continuum/fn/StratifiedVolumeOperations.hpp"
#include "stratified-continuum/service/StratifiedMatterVolumeTileCache.hpp"
#include "stratified-daytime-coupling/fn/AdvanceLiveStratifiedDaytimeSession.hpp"
#include "surface-chart/fn/TerrainChart.hpp"
#include "surface-relief/fn/PrepareSurfaceRelief.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"
#include "surface-volumetric-terrain/VolumetricTerrainTestFixtures.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <glm/geometric.hpp>
#include <memory>
#include <stop_token>
#include <type_traits>
#include <vector>

namespace derivean::engine::test {
namespace {

using namespace derivean::engine::stratifiedContinuum;
using namespace derivean::engine::stratifiedDaytimeCoupling;
using namespace derivean::engine::surfaceExplorer;
using namespace derivean::engine::surfaceFlowPatch;
using namespace derivean::engine::test::daytimeCouplingFixture;
using namespace derivean::engine::test::volumetricFixtures;

} // namespace

bool checkLiveDaytimeEpochAndPinningTests() {
    core::WorkQueue workQueue{4U};
    planetRun::Configuration configuration{};
    configuration.seed = 2028U;
    configuration.surfaceRefinements = 2U;
    configuration.stepCount = 4'568U;
    configuration.targetStep = 0U;
    const auto baseResult = planetRun::PlanetModel::initialize(configuration, 575U, std::stop_token{}, workQueue);
    if (!baseResult || !*baseResult || !(*baseResult)->columns()) {
        return false;
    }
    const planetRun::Snapshot snapshotZero = **baseResult;
    const auto reliefZero = prepareSurfaceRelief(snapshotZero);
    if (!reliefZero || !reliefZero->stratifiedContinuumCache || !reliefZero->planetaryCells) {
        return false;
    }
    const double radiusMeters = snapshotZero.columns()->parameters.referenceRadiusMeters;
    SurfaceExplorer explorer = makeMidLatitudeVolumetricExplorer();
    static_cast<void>(alignTerrainChart(explorer, radiusMeters));
    const StratifiedContinuumMaterialCatalog catalog = buildDefaultStratifiedContinuumCatalog();
    const std::array<double, maximumReactiveSoluteSpeciesCount> zeroSolutes{};

    std::vector<std::vector<StratifiedColumnSpan>> columns(8U * 8U);
    for (auto& column : columns) {
        column.push_back(makeStratifiedColumnSpan(0.0, 6.0, coarseSiliciclasticEndMemberSolidRowIndex, 0.25, 0.50, 0.0,
                                                  293.15, aqueousCarrierFluidRowIndex, 0.10, zeroSolutes, catalog));
    }
    const StratifiedMatterVolumeTileKey pinnedKey{explicitStratifiedTileCubeFaceIndex, 600U, 600U};
    reliefZero->stratifiedContinuumCache->registerMutableTile(buildExplicitStratifiedMatterVolumeTile(
        pinnedKey, explorer.up, explorer.east, -explorer.south, radiusMeters, 0.0, catalog,
        buildStratifiedVolumeFromColumnSpans(8U, 8U, 1.0, -4.0, -4.0, 0.0, std::move(columns), catalog)));
    const bool mutated = reliefZero->stratifiedContinuumCache->mutateResidentTileWithDirtyBounds(
        pinnedKey, [](StratifiedMatterVolumeTile& tile, StratifiedTileDirtyBounds& boundsOut) {
            tile.volume.spans[0U].topElevationMeters = 4.25;
            boundsOut.hasVisualOrCollisionChange = true;
            return true;
        });

    // Probe 45 distinct distant tiles (> 32-slot LRU capacity): mutated tile must remain pinned.
    StratifiedTileCompilationParameters probeParameters{};
    probeParameters.columnCountEast = 8U;
    probeParameters.columnCountNorth = 8U;
    for (int probeIndex = 0; probeIndex < 45; ++probeIndex) {
        const double longitude = 0.12 * static_cast<double>(probeIndex);
        const double latitude = -0.7 + 0.03 * static_cast<double>(probeIndex);
        const glm::dvec3 direction = glm::normalize(glm::dvec3{
            std::cos(latitude) * std::cos(longitude), std::sin(latitude), std::cos(latitude) * std::sin(longitude)});
        static_cast<void>(reliefZero->stratifiedContinuumCache->acquireOrCompileTile(
            *reliefZero->planetaryCells, direction, radiusMeters, probeParameters));
    }
    const auto pinnedAfterSweep = reliefZero->stratifiedContinuumCache->findResidentTileCoveringDirection(explorer.up);
    const bool pinnedSurvived = mutated && reliefZero->stratifiedContinuumCache->containsTileKey(pinnedKey) &&
                                pinnedAfterSweep && pinnedAfterSweep->tileRevision >= 1U &&
                                std::abs(pinnedAfterSweep->volume.spans[0U].topElevationMeters - 4.25) < 1.0e-9;

    // Seed session state with an applied crater event and SWE solutes, then advance +60 s in DayTime.
    LocalSurfaceFlowPatch patch = buildSphereAnchoredWaterPatch(explorer, radiusMeters, 4U, 2.0, 6.0, 575U);
    patch.tileKey.sourceMatterRevision = reliefZero->sourceMatterRevision;
    const StratifiedEventTileApplicationKey seededEventKey{.eventIdentifier = 777U, .tileKey = pinnedKey};
    StratifiedDaytimeSessionState sessionState{};
    sessionState.sourceRunIdentity = reliefZero->sourceRunIdentity;
    sessionState.sourceMatterRevision = reliefZero->sourceMatterRevision;
    sessionState.lastSourceTimestamp = reliefZero->sourceTimestamp;
    sessionState.lastSourceTimeMode = reliefZero->sourceTimeMode;
    sessionState.hasSourceTimestamp = reliefZero->hasSourceTimestamp;
    sessionState.appliedBolideCraterEvents.insert(seededEventKey);
    sessionState.surfaceFlowDissolvedSolutesByTileKey[patch.tileKey].assign(
        patch.state.cells.size(), std::array<double, maximumReactiveSoluteSpeciesCount>{0.42, 0.0, 0.0, 0.0});

    auto daytimeColumns = std::make_shared<simulation::planetColumns::PlanetColumns>(*snapshotZero.columns());
    daytimeColumns->revision += 1U;
    auto daytimeSample = std::make_shared<std::remove_cvref_t<decltype(*snapshotZero.sample)>>(*snapshotZero.sample);
    daytimeSample->columns = daytimeColumns;
    daytimeSample->time.mode = simulation::time::TimeMode::DayTime;
    daytimeSample->time.elapsedSeconds.wholeSeconds += 60;
    planetRun::Snapshot daytimeSnapshot = snapshotZero;
    daytimeSnapshot.sample = daytimeSample;
    const auto reliefDaytime = prepareSurfaceRelief(daytimeSnapshot, reliefZero);
    patch.tileKey.sourceMatterRevision = reliefDaytime ? reliefDaytime->sourceMatterRevision : 0U;
    const auto daytimeOutcome =
        advanceLiveStratifiedDaytimeSession(sessionState, LiveStratifiedDaytimeStepInputs{
                                                              .relief = reliefDaytime.get(),
                                                              .observerDirectionUnit = explorer.up,
                                                              .planetRadiusMeters = radiusMeters,
                                                              .stepDeltaSeconds = 0.25,
                                                              .activeSurfaceFlowPatch = &patch,
                                                              .ensureNearFieldTiles = false,
                                                          });
    const bool preservedSolutesAcrossDaytime =
        sessionState.surfaceFlowDissolvedSolutesByTileKey.contains(patch.tileKey) &&
        sessionState.surfaceFlowDissolvedSolutesByTileKey[patch.tileKey][0U][0U] > 0.30 &&
        sessionState.appliedBolideCraterEvents.contains(seededEventKey);

    // Advance +1 Myr in DeepTime: both tile cache and DayTime session state must reset cleanly.
    auto deepColumns = std::make_shared<simulation::planetColumns::PlanetColumns>(*daytimeColumns);
    deepColumns->revision += 1U;
    auto deepSample = std::make_shared<std::remove_cvref_t<decltype(*daytimeSample)>>(*daytimeSample);
    deepSample->columns = deepColumns;
    deepSample->time.mode = simulation::time::TimeMode::DeepTime;
    deepSample->time.elapsedSeconds.wholeSeconds += 31'557'600'000'000LL;
    planetRun::Snapshot deepSnapshot = daytimeSnapshot;
    deepSnapshot.sample = deepSample;
    const auto reliefDeep = prepareSurfaceRelief(deepSnapshot, reliefDaytime);
    static_cast<void>(advanceLiveStratifiedDaytimeSession(sessionState, LiveStratifiedDaytimeStepInputs{
                                                                            .relief = reliefDeep.get(),
                                                                            .observerDirectionUnit = explorer.up,
                                                                            .planetRadiusMeters = radiusMeters,
                                                                            .stepDeltaSeconds = 0.25,
                                                                            .ensureNearFieldTiles = false,
                                                                        }));

    if (!pinnedSurvived || !reliefDaytime ||
        reliefDaytime->stratifiedContinuumCache != reliefZero->stratifiedContinuumCache ||
        !daytimeOutcome.allTileStepsAccepted || !preservedSolutesAcrossDaytime || !reliefDeep ||
        !reliefDeep->stratifiedContinuumCache ||
        reliefDeep->stratifiedContinuumCache == reliefDaytime->stratifiedContinuumCache ||
        reliefDeep->stratifiedContinuumCache->residentTileCount() != 0U ||
        !sessionState.appliedBolideCraterEvents.empty() || !sessionState.surfaceFlowDissolvedSolutesByTileKey.empty()) {
        std::printf("stratifiedDaytimeCoupling FAIL: LRU/epoch persistence (pinned=%d sameCacheDay=%d solutes=%d "
                    "deepReset=%d events=%zu)\n",
                    static_cast<int>(pinnedSurvived),
                    static_cast<int>(reliefDaytime &&
                                     reliefDaytime->stratifiedContinuumCache == reliefZero->stratifiedContinuumCache),
                    static_cast<int>(preservedSolutesAcrossDaytime),
                    static_cast<int>(reliefDeep &&
                                     reliefDeep->stratifiedContinuumCache != reliefDaytime->stratifiedContinuumCache),
                    sessionState.appliedBolideCraterEvents.size());
        return false;
    }
    return true;
}

} // namespace derivean::engine::test
