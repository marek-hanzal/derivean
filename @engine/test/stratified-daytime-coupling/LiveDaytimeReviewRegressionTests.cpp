#include "stratified-daytime-coupling/DaytimeCouplingTestFixtures.hpp"
#include "stratified-daytime-coupling/StratifiedDaytimeCouplingTests.hpp"

#include "stratified-continuum/fn/BuildDefaultStratifiedCatalog.hpp"
#include "stratified-continuum/fn/CompileRegionalStratifiedMatterVolume.hpp"
#include "stratified-continuum/fn/StratifiedVolumeOperations.hpp"
#include "stratified-continuum/service/StratifiedMatterVolumeTileCache.hpp"
#include "stratified-daytime-coupling/fn/AdvanceLiveStratifiedDaytimeSession.hpp"
#include "stratified-daytime-coupling/fn/CoupledSurfaceFlowHelpers.hpp"
#include "surface-chart/fn/TerrainChart.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"
#include "surface-volumetric-terrain/VolumetricTerrainTestFixtures.hpp"
#include "surface-volumetric-terrain/schema/VolumetricTerrainBrickKey.hpp"
#include "surface-volumetric-terrain/schema/VolumetricTerrainCacheRevision.hpp"
#include "surface-volumetric-terrain/service/VolumetricTerrainBrickCache.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <array>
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

bool verifySixtyHertzWindQuantizedInvalidation() {
    SurfaceExplorer explorer = makeMidLatitudeVolumetricExplorer();
    static_cast<void>(alignTerrainChart(explorer, testEarthRadiusMeters));
    const auto planetary = buildSyntheticVolumetricPlanet(explorer, SyntheticVolumetricPlanetConfiguration{
                                                                        .baseElevationMeters = 4.0,
                                                                        .eastSlopeGradient = 0.0,
                                                                        .soilThicknessMeters = 0.5F,
                                                                    });
    const StratifiedContinuumMaterialCatalog catalog = buildDefaultStratifiedContinuumCatalog();
    const std::array<double, maximumReactiveSoluteSpeciesCount> zeroSolutes{};
    std::vector<std::vector<StratifiedColumnSpan>> columns(16U * 16U);
    for (auto& column : columns) {
        column.push_back(makeStratifiedColumnSpan(0.0, 4.0, coarseSiliciclasticEndMemberSolidRowIndex, 0.30, 0.0, 0.0,
                                                  293.15, aqueousCarrierFluidRowIndex, 0.0, zeroSolutes, catalog));
    }
    auto tileCache = std::make_shared<StratifiedMatterVolumeTileCache>(4U);
    tileCache->registerMutableTile(buildExplicitStratifiedMatterVolumeTile(
        StratifiedMatterVolumeTileKey{explicitStratifiedTileCubeFaceIndex, 501U, 501U}, explorer.up, explorer.east,
        -explorer.south, testEarthRadiusMeters, 0.0, catalog,
        buildStratifiedVolumeFromColumnSpans(16U, 16U, 1.0, -8.0, -8.0, 0.0, std::move(columns), catalog)));
    const SurfaceRelief relief{
        .planetaryCells = planetary,
        .stratifiedContinuumCache = tileCache,
        .sourceRunIdentity = 501U,
        .sourceMatterRevision = 1U,
        .baseRevision = 1U,
    };

    const VolumetricTerrainBrickKey upwindBrickKey{-8, 0, -2, 4U, 0U};
    const VolumetricTerrainBrickKey untouchedCenterBrickKey{-2, 0, -2, 4U, 0U};
    const std::array<VolumetricTerrainBrickKey, 2U> watchedKeys{upwindBrickKey, untouchedCenterBrickKey};
    core::WorkQueue workQueue{4U};
    VolumetricTerrainBrickCache brickCache{16U};
    const VolumetricTerrainCacheRevision revisionBefore = buildVolumetricTerrainCacheRevision(relief, 1U);
    static_cast<void>(brickCache.requestVisibleBricks(explorer, *planetary, testEarthRadiusMeters, revisionBefore,
                                                      watchedKeys, &workQueue, 2U, nullptr, &relief));
    const std::uint64_t cacheRevisionBefore = tileCache->mutationRevision();

    StratifiedDaytimeSessionState sessionState{};
    const LiveStratifiedDaytimeStepInputs inputs{
        .relief = &relief,
        .observerDirectionUnit = explorer.up,
        .planetRadiusMeters = testEarthRadiusMeters,
        .stepDeltaSeconds = 1.0 / 60.0,
        .ensureNearFieldTiles = false,
        .overrideWindVelocityEastNorthMetersPerSecond = glm::dvec2{25.0, 0.0},
        .workQueue = &workQueue,
    };
    for (int frameIndex = 0; frameIndex < 300; ++frameIndex) {
        const auto outcome = advanceLiveStratifiedDaytimeSession(sessionState, inputs);
        if (!outcome.allTileStepsAccepted) {
            return false;
        }
    }
    const std::uint64_t cacheRevisionAfter = tileCache->mutationRevision();
    const auto tileAfter = tileCache->findResidentTileCoveringDirection(explorer.up);
    const double upwindTopAfterMeters =
        tileAfter ? getColumnSpans(tileAfter->volume, 0U, 8U).back().topElevationMeters : 4.0;
    bool fullClear = false;
    const auto evictedKeys = brickCache.synchronizeRevision(
        explorer, testEarthRadiusMeters, buildVolumetricTerrainCacheRevision(relief, 1U), &relief, &fullClear);
    const bool upwindEvicted = std::find(evictedKeys.begin(), evictedKeys.end(), upwindBrickKey) != evictedKeys.end();
    const bool centerEvicted =
        std::find(evictedKeys.begin(), evictedKeys.end(), untouchedCenterBrickKey) != evictedKeys.end();
    if (!(cacheRevisionAfter > cacheRevisionBefore) || !(cacheRevisionAfter < cacheRevisionBefore + 60U) ||
        !(upwindTopAfterMeters < 3.9994) || fullClear || !upwindEvicted || centerEvicted) {
        std::printf("stratifiedDaytimeCoupling FAIL: 60Hz wind invalidation (rev=%llu->%llu top=%.5f full=%d "
                    "upwindEvicted=%d centerEvicted=%d)\n",
                    static_cast<unsigned long long>(cacheRevisionBefore),
                    static_cast<unsigned long long>(cacheRevisionAfter), upwindTopAfterMeters,
                    static_cast<int>(fullClear), static_cast<int>(upwindEvicted), static_cast<int>(centerEvicted));
        return false;
    }
    return true;
}

bool verifyGeometricOnlyPartialCellBedDeltas() {
    SurfaceExplorer explorer = makeMidLatitudeVolumetricExplorer();
    static_cast<void>(alignTerrainChart(explorer, testEarthRadiusMeters));
    const StratifiedContinuumMaterialCatalog catalog = buildDefaultStratifiedContinuumCatalog();
    const std::array<double, maximumReactiveSoluteSpeciesCount> zeroSolutes{};

    // One 1 m x 1 m 18 m tall bank column overlapping the corner of a 2 m x 2 m (4 m^2) channel cell at bed = 2.0 m.
    std::vector<std::vector<StratifiedColumnSpan>> bankColumns(1U);
    bankColumns[0U].push_back(makeStratifiedColumnSpan(0.0, 18.0, coarseSiliciclasticEndMemberSolidRowIndex, 0.30, 0.60,
                                                       0.0, 293.15, aqueousCarrierFluidRowIndex, 0.05, zeroSolutes,
                                                       catalog));
    StratifiedMatterVolume bankVolume =
        buildStratifiedVolumeFromColumnSpans(1U, 1U, 1.0, 0.0, 0.0, 0.0, std::move(bankColumns), catalog);
    auto bankCache = std::make_shared<StratifiedMatterVolumeTileCache>(4U);
    bankCache->registerMutableTile(buildExplicitStratifiedMatterVolumeTile(
        StratifiedMatterVolumeTileKey{explicitStratifiedTileCubeFaceIndex, 502U, 502U}, explorer.up, explorer.east,
        -explorer.south, testEarthRadiusMeters, 0.0, catalog, std::move(bankVolume)));
    const SurfaceRelief bankRelief{
        .stratifiedContinuumCache = bankCache,
        .sourceRunIdentity = 502U,
        .sourceMatterRevision = 1U,
    };

    LocalSurfaceFlowPatch patch = buildSphereAnchoredWaterPatch(explorer, testEarthRadiusMeters, 4U, 2.0, 2.0, 502U);
    const std::size_t channelCellIndex = 1U * 4U + 2U; // East in [0..2 m], South in [-2..0 m] (North in [0..2 m]).
    patch.state.cells[channelCellIndex].mobileDepthMeters = 0.8;
    patch.hasActiveMobileFlow = true;

    StratifiedDaytimeSessionState bankSession{};
    const auto wettingOutcome =
        advanceLiveStratifiedDaytimeSession(bankSession, LiveStratifiedDaytimeStepInputs{
                                                             .relief = &bankRelief,
                                                             .observerDirectionUnit = explorer.up,
                                                             .planetRadiusMeters = testEarthRadiusMeters,
                                                             .stepDeltaSeconds = 2.0,
                                                             .activeSurfaceFlowPatch = &patch,
                                                             .ensureNearFieldTiles = false,
                                                             .advanceSurfaceFlowHydrodynamics = false,
                                                             .overridePrecipitationFluxMetersPerSecond = 5.0e-4,
                                                         });
    const auto bankTileAfter = bankCache->findResidentTileCoveringDirection(explorer.up);
    const double bankSaturationAfter =
        bankTileAfter ? getColumnSpans(bankTileAfter->volume, 0U, 0U).back().poreFluid.saturationFraction : 0.0;
    const double channelBedAfterWettingMeters = patch.state.cells[channelCellIndex].bedElevationMeters;

    // Now test geometric debris delta: +4.0 m on 2 of 4 1 m^2 sub-columns inside a 4 m^2 SWE cell -> +2.0 m bed rise.
    std::vector<std::vector<StratifiedColumnSpan>> beforeColumns(4U);
    std::vector<std::vector<StratifiedColumnSpan>> afterColumns(4U);
    for (std::size_t index = 0U; index < 4U; ++index) {
        beforeColumns[index].push_back(makeStratifiedColumnSpan(0.0, 2.0, coarseSiliciclasticEndMemberSolidRowIndex,
                                                                0.25, 0.60, 0.0, 293.15, aqueousCarrierFluidRowIndex,
                                                                0.05, zeroSolutes, catalog));
        afterColumns[index].push_back(
            makeStratifiedColumnSpan(0.0, index < 2U ? 6.0 : 2.0, coarseSiliciclasticEndMemberSolidRowIndex, 0.25, 0.60,
                                     0.0, 293.15, aqueousCarrierFluidRowIndex, 0.05, zeroSolutes, catalog));
    }
    const StratifiedMatterVolume beforeBedVolume =
        buildStratifiedVolumeFromColumnSpans(2U, 2U, 1.0, 0.0, 0.0, 0.0, std::move(beforeColumns), catalog);
    const StratifiedMatterVolume afterBedVolume =
        buildStratifiedVolumeFromColumnSpans(2U, 2U, 1.0, 0.0, 0.0, 0.0, std::move(afterColumns), catalog);
    CoupledSurfaceFlowTarget target = makeCoupledSurfaceFlowTargetFromPatch(patch, aqueousCarrierFluidRowIndex);
    synchronizeSurfaceFlowBedElevationDeltas(beforeBedVolume, afterBedVolume, &target);
    const double channelBedAfterDebrisMeters = patch.state.cells[channelCellIndex].bedElevationMeters;

    if (!wettingOutcome.allTileStepsAccepted || !(bankSaturationAfter > 0.05) ||
        std::abs(channelBedAfterWettingMeters - 2.0) > 1.0e-12 ||
        std::abs(channelBedAfterDebrisMeters - 4.0) > 1.0e-12) {
        std::printf("stratifiedDaytimeCoupling FAIL: partial-cell bed deltas (sat=%.4f wetBed=%.4f debrisBed=%.4f)\n",
                    bankSaturationAfter, channelBedAfterWettingMeters, channelBedAfterDebrisMeters);
        return false;
    }
    return true;
}

} // namespace

bool checkLiveDaytimeReviewRegressionTests() {
    return verifySixtyHertzWindQuantizedInvalidation() && verifyGeometricOnlyPartialCellBedDeltas() &&
           checkLiveDaytimeEpochAndPinningTests();
}

} // namespace derivean::engine::test
