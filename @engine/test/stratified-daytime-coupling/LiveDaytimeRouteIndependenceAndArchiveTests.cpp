#include "stratified-continuum/StratifiedSpanBitwiseCompare.hpp"
#include "stratified-daytime-coupling/StratifiedDaytimeCouplingTests.hpp"

#include "planet-run/schema/PlanetModel.hpp"
#include "seismic-mechanics/schema/LiveSeismicSystem.hpp"
#include "stratified-continuum/fn/CompileRegionalStratifiedMatterVolume.hpp"
#include "stratified-continuum/fn/EvaluateStratifiedMatterVolumeTile.hpp"
#include "stratified-continuum/fn/StratifiedVolumeOperations.hpp"
#include "stratified-continuum/service/StratifiedMatterVolumeTileCache.hpp"
#include "stratified-daytime-coupling/fn/AdvanceLiveStratifiedDaytimeSession.hpp"
#include "surface-bolides/schema/LiveBolideCraterLedger.hpp"
#include "surface-relief/fn/PrepareSurfaceRelief.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <cstdint>
#include <cstdio>
#include <glm/geometric.hpp>
#include <memory>

namespace derivean::engine::test {

[[nodiscard]] planetRun::Snapshot buildRouteIndependenceOutcropSnapshot(core::WorkQueue& workQueue);
[[nodiscard]] bool checkLiveDaytimeArchiveCapTest();

namespace {

using namespace derivean::engine::stratifiedContinuum;
using namespace derivean::engine::stratifiedDaytimeCoupling;
using namespace derivean::engine::surfaceExplorer;

bool verifyRouteIndependentCatchUpAndMutatedTileArchive() {
    core::WorkQueue singleQueue{1U};
    core::WorkQueue quadQueue{4U};
    const planetRun::Snapshot snapshot = buildRouteIndependenceOutcropSnapshot(quadQueue);
    const auto baseRelief = prepareSurfaceRelief(snapshot);
    if (!baseRelief || !baseRelief->planetaryCells) {
        return false;
    }

    const double radiusMeters = snapshot.columns()->parameters.referenceRadiusMeters;
    const StratifiedTileCompilationParameters defaultParameters{};
    const double tilePitchMeters = computeStratifiedTileNominalPitchMeters(
        static_cast<double>(defaultParameters.columnCountEast) * defaultParameters.columnSpacingMeters,
        defaultParameters.edgeBlendMarginMeters);
    const std::uint32_t tilesPerFace = computeStratifiedTilesPerCubeFace(radiusMeters, tilePitchMeters);
    const StratifiedMatterVolumeTileKey tileXKey =
        locateStratifiedContinuumTileKey({1.0, 0.0, 0.0}, radiusMeters, tilePitchMeters);
    const StratifiedTileTangentFrame tileXFrame = buildStratifiedTileTangentFrame(tileXKey, tilesPerFace);
    const auto offsetEastDirection = [&](double eastOffsetMeters) {
        return glm::normalize(tileXFrame.centerDirectionUnit +
                              (eastOffsetMeters / radiusMeters) * tileXFrame.eastAxisUnit);
    };

    surfaceBolides::LiveBolideCraterLedger bolideLedger{};
    surfaceBolides::PersistentBolideCraterEdit craterEdit{};
    craterEdit.eventIdentifier = 9501U;
    craterEdit.crater.centerDirectionX = static_cast<float>(tileXFrame.centerDirectionUnit.x);
    craterEdit.crater.centerDirectionY = static_cast<float>(tileXFrame.centerDirectionUnit.y);
    craterEdit.crater.centerDirectionZ = static_cast<float>(tileXFrame.centerDirectionUnit.z);
    craterEdit.crater.rimRadiusMeters = 6.0F;
    craterEdit.crater.excavationDepthMeters = 3.5F;
    if (!bolideLedger.craters.append(craterEdit)) {
        return false;
    }

    seismicMechanics::LiveSeismicSystem seismicSystem{};
    seismicSystem.currentTimestamp = {.wholeSeconds = 10, .fractionalSeconds = 0.25};
    seismicMechanics::SeismicWaveEvent wave{};
    wave.eventIdentifier = 9602U;
    wave.originTimestamp = {.wholeSeconds = 10, .fractionalSeconds = 0.0};
    wave.epicenterDirectionUnit = offsetEastDirection(180.0);
    wave.planetRadiusMeters = radiusMeters;
    wave.hypocenterDepthMeters = 150.0;
    wave.seismicMomentNewtonMeters = 1.2e18;
    wave.momentMagnitude = 6.0;
    seismicSystem.activeWaves.push_back(wave);

    const auto makeInputs = [&](const SurfaceRelief& relief, const glm::dvec3& observerUnit, double deltaSeconds,
                                bool includeBolide, bool includeSeismic, core::WorkQueue* workQueue) {
        return LiveStratifiedDaytimeStepInputs{
            .relief = &relief,
            .observerDirectionUnit = observerUnit,
            .planetRadiusMeters = radiusMeters,
            .surfaceGravityMetersPerSecondSquared = 9.80665,
            .stepDeltaSeconds = deltaSeconds,
            .liveBolideCraterLedger = includeBolide ? &bolideLedger : nullptr,
            .liveSeismicSystem = includeSeismic ? &seismicSystem : nullptr,
            .ensureNearFieldTiles = true,
            .overridePrecipitationFluxMetersPerSecond = 3.5e-4,
            .overrideWindVelocityEastNorthMetersPerSecond = glm::dvec2{20.0, 4.0},
            .workQueue = workQueue,
        };
    };

    const auto runRouteA = [&](core::WorkQueue* workQueue) -> std::shared_ptr<const StratifiedMatterVolumeTile> {
        SurfaceRelief relief = *baseRelief;
        relief.stratifiedContinuumCache = std::make_shared<StratifiedMatterVolumeTileCache>(4U, 128.0, 8U);
        StratifiedDaytimeSessionState session{};
        for (int quantum = 1; quantum <= 16; ++quantum) {
            const auto outcome =
                advanceLiveStratifiedDaytimeSession(session, makeInputs(relief, tileXFrame.centerDirectionUnit, 0.25,
                                                                        quantum >= 9, quantum >= 13, workQueue));
            if (!outcome.allTileStepsAccepted) {
                return nullptr;
            }
        }
        return relief.stratifiedContinuumCache->findResidentTileByKey(tileXKey);
    };

    const auto tileRouteASingle = runRouteA(&singleQueue);
    const auto tileRouteAQuad = runRouteA(&quadQueue);

    // Route B: mutate Tile X for 1.0 s, walk 500+ m away forcing Tile X into compact archive (cache cap = 2),
    // advance 1.0 -> 4.0 s in 1/60 s frames while bolide & seismic hazards occur, then return at t = 4.0 s (dt = 0).
    SurfaceRelief reliefB = *baseRelief;
    reliefB.stratifiedContinuumCache = std::make_shared<StratifiedMatterVolumeTileCache>(2U, 128.0, 4U);
    StratifiedDaytimeSessionState sessionB{};
    for (int quantum = 1; quantum <= 4; ++quantum) {
        if (!advanceLiveStratifiedDaytimeSession(
                 sessionB, makeInputs(reliefB, tileXFrame.centerDirectionUnit, 0.25, false, false, &quadQueue))
                 .allTileStepsAccepted) {
            return false;
        }
    }
    const double initialCraterTopMeters =
        getColumnSpans(reliefB.stratifiedContinuumCache->findResidentTileByKey(tileXKey)->volume, 64U, 64U)
            .back()
            .topElevationMeters;
    bool observedTileXArchived = false;
    for (int frameIndex = 0; frameIndex < 180; ++frameIndex) {
        const double observerOffsetMeters = (frameIndex < 15) ? 500.0 : ((frameIndex < 30) ? 900.0 : 1'300.0);
        if (!advanceLiveStratifiedDaytimeSession(
                 sessionB, makeInputs(reliefB, offsetEastDirection(observerOffsetMeters), 1.0 / 60.0, frameIndex >= 60,
                                      frameIndex >= 120, &quadQueue))
                 .allTileStepsAccepted) {
            return false;
        }
        if (reliefB.stratifiedContinuumCache->residentTileCount() > 2U) {
            std::printf("stratifiedDaytimeCoupling FAIL: P3-1 resident tile cap exceeded (%zu > 2)\n",
                        reliefB.stratifiedContinuumCache->residentTileCount());
            return false;
        }
        if (!reliefB.stratifiedContinuumCache->containsTileKey(tileXKey) &&
            reliefB.stratifiedContinuumCache->containsArchivedTileKey(tileXKey)) {
            observedTileXArchived = true;
        }
    }
    const auto returnOutcomeB = advanceLiveStratifiedDaytimeSession(
        sessionB, makeInputs(reliefB, tileXFrame.centerDirectionUnit, 0.0, true, true, &quadQueue));
    const auto tileRouteB = reliefB.stratifiedContinuumCache->findResidentTileByKey(tileXKey);

    // Route C: never visit Tile X until t = 4.0 s, then arrive with dt = 0.0 catch-up.
    SurfaceRelief reliefC = *baseRelief;
    reliefC.stratifiedContinuumCache = std::make_shared<StratifiedMatterVolumeTileCache>(2U, 128.0, 4U);
    StratifiedDaytimeSessionState sessionC{};
    for (int frameIndex = 0; frameIndex < 240; ++frameIndex) {
        if (!advanceLiveStratifiedDaytimeSession(sessionC, makeInputs(reliefC, offsetEastDirection(1'300.0), 1.0 / 60.0,
                                                                      frameIndex >= 120, frameIndex >= 180, &quadQueue))
                 .allTileStepsAccepted) {
            return false;
        }
    }
    const auto arrivalOutcomeC = advanceLiveStratifiedDaytimeSession(
        sessionC, makeInputs(reliefC, tileXFrame.centerDirectionUnit, 0.0, true, true, &quadQueue));
    const auto tileRouteC = reliefC.stratifiedContinuumCache->findResidentTileByKey(tileXKey);

    const double finalCraterTopMeters =
        tileRouteB ? getColumnSpans(tileRouteB->volume, 64U, 64U).back().topElevationMeters : initialCraterTopMeters;
    if (!tileRouteASingle || !tileRouteAQuad || !tileRouteB || !tileRouteC || !observedTileXArchived ||
        !returnOutcomeB.allTileStepsAccepted || !arrivalOutcomeC.allTileStepsAccepted ||
        reliefB.stratifiedContinuumCache->queryTileLastAdvancedQuantum(tileXKey) != 16U ||
        reliefC.stratifiedContinuumCache->queryTileLastAdvancedQuantum(tileXKey) != 16U ||
        !(finalCraterTopMeters < initialCraterTopMeters - 1.0) ||
        !areStratifiedVolumeSpansBitwiseIdentical(tileRouteASingle->volume, tileRouteAQuad->volume) ||
        !areStratifiedVolumeSpansBitwiseIdentical(tileRouteASingle->volume, tileRouteB->volume) ||
        !areStratifiedVolumeSpansBitwiseIdentical(tileRouteASingle->volume, tileRouteC->volume)) {
        std::printf(
            "stratifiedDaytimeCoupling FAIL: P1-2 route independence (archived=%d qB=%llu qC=%llu "
            "top=%.2f->%.2f)\n",
            static_cast<int>(observedTileXArchived),
            static_cast<unsigned long long>(reliefB.stratifiedContinuumCache->queryTileLastAdvancedQuantum(tileXKey)),
            static_cast<unsigned long long>(reliefC.stratifiedContinuumCache->queryTileLastAdvancedQuantum(tileXKey)),
            initialCraterTopMeters, finalCraterTopMeters);
        return false;
    }
    return true;
}

} // namespace

bool checkLiveDaytimeRouteIndependenceAndArchiveTests() {
    return verifyRouteIndependentCatchUpAndMutatedTileArchive() && checkLiveDaytimeArchiveCapTest();
}

} // namespace derivean::engine::test
