#pragma once

#include "planet-run/schema/PlanetModel.hpp"
#include "stratified-continuum/service/StratifiedMatterVolumeTileCache.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-relief/fn/PrepareSurfaceRelief.hpp"
#include "surface-volumetric-terrain/VolumetricTerrainCoreChecks.hpp"
#include "surface-volumetric-terrain/schema/VolumetricTerrainBrickKey.hpp"
#include "surface-volumetric-terrain/schema/VolumetricTerrainCacheRevision.hpp"
#include "surface-volumetric-terrain/service/VolumetricTerrainBrickCache.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <chrono>
#include <cstdio>
#include <memory>
#include <stop_token>
#include <type_traits>
#include <vector>

namespace derivean::engine::test::dayTimeContinuity {

// Verifies Wave 1 Part 3 invariants:
// 1. Ambient DayTime column commits (diurnal skin temperature shifts below incandescence with unchanged relief)
//    reuse PlanetarySurfaceRelief, preserve baseRevision, keep landing/re-sync well below 50 ms, and evict zero
//    resident VolumetricTerrainBrickCache bricks.
// 2. Real macroscopic crustal elevation changes during DayTime still invalidate baseRevision cleanly.
// 3. Registering a localized StratifiedMatterVolumeTile evicts only overlapping bricks while keeping distant bricks.
[[nodiscard]] inline bool checkDayTimeCacheContinuityAndLocalizedInvalidation() {
    using namespace derivean::engine::surfaceExplorer;
    using namespace derivean::engine::surfaceVolumetricTerrain;

    core::WorkQueue workQueue{4U};
    planetRun::Configuration configuration{};
    configuration.seed = 4242U;
    configuration.surfaceRefinements = 3U;
    configuration.stepCount = 4'568U;
    configuration.targetStep = 0U;
    const auto initialized = planetRun::PlanetModel::initialize(configuration, 5740U, std::stop_token{}, workQueue);
    if (!initialized || !*initialized || !(*initialized)->columns()) {
        std::fprintf(stderr, "[FAIL] DayTimeContinuity: failed to initialize planet snapshot\n");
        return false;
    }

    const planetRun::Snapshot& baseSnapshot = **initialized;
    auto dayTimeColumns = std::make_shared<simulation::planetColumns::PlanetColumns>(*baseSnapshot.columns());
    for (std::uint32_t index = 0U; index < dayTimeColumns->columnCount(); ++index) {
        dayTimeColumns->surfaceTemperatureKelvin[index] = 285.0;
        dayTimeColumns->crustTemperatureKelvin[index] = 300.0;
        dayTimeColumns->surfaceLiquidFraction[index] = 0.0;
        dayTimeColumns->elevationMeters[index] = 120.0;
        dayTimeColumns->waterMassKilograms[index] = 0.0;
        dayTimeColumns->surfaceIceFraction[index] = 0.0;
        dayTimeColumns->surfaceIceMassKilograms[index] = 0.0;
    }
    dayTimeColumns->revision += 1U;

    auto firstSample = std::make_shared<std::remove_cvref_t<decltype(*baseSnapshot.sample)>>(*baseSnapshot.sample);
    firstSample->columns = dayTimeColumns;
    firstSample->time.mode = simulation::time::TimeMode::DayTime;
    planetRun::Snapshot firstSnapshot = baseSnapshot;
    firstSnapshot.sample = firstSample;

    const auto firstRelief = prepareSurfaceRelief(firstSnapshot, {}, &workQueue);
    if (!firstRelief || !firstRelief->planetaryCells) {
        std::fprintf(stderr, "[FAIL] DayTimeContinuity: failed to prepare initial DayTime relief\n");
        return false;
    }

    const double radiusMeters = firstSnapshot.reference.meanSurfaceRadiusMeters;
    SurfaceExplorer explorer = placeSurfaceExplorer({1.0, 0.0, 0.0});
    settleSurfaceLanding(explorer, radiusMeters, *firstRelief);

    VolumetricTerrainBrickCache brickCache{256U};
    const VolumetricTerrainCacheRevision firstRevision = buildVolumetricTerrainCacheRevision(*firstRelief, 0U);
    const std::vector<VolumetricTerrainBrickKey> probeKeys{
        VolumetricTerrainBrickKey{0, 112, 0, 16U, 0U},
        VolumetricTerrainBrickKey{512, 112, 512, 16U, 0U},
    };
    static_cast<void>(brickCache.requestVisibleBricks(explorer, *firstRelief->planetaryCells, radiusMeters,
                                                      firstRevision, probeKeys, &workQueue, 8U, nullptr,
                                                      firstRelief.get(), false, false));
    if (brickCache.residentBrickCount() != 2U) {
        std::fprintf(stderr, "[FAIL] DayTimeContinuity: expected 2 resident bricks, got %zu\n",
                     brickCache.residentBrickCount());
        return false;
    }

    // Ambient DayTime tick: revision increments and temperature shifts by +4 K (< 600 K), zero relief change.
    auto ambientColumns = std::make_shared<simulation::planetColumns::PlanetColumns>(*dayTimeColumns);
    ambientColumns->revision += 1U;
    for (double& temperatureKelvin : ambientColumns->surfaceTemperatureKelvin) {
        temperatureKelvin += 4.0;
    }
    auto ambientSample = std::make_shared<std::remove_cvref_t<decltype(*firstSample)>>(*firstSample);
    ambientSample->columns = ambientColumns;
    ambientSample->time.elapsedSeconds.wholeSeconds += 60;
    planetRun::Snapshot ambientSnapshot = firstSnapshot;
    ambientSnapshot.sample = ambientSample;

    const auto ambientPrepStarted = std::chrono::steady_clock::now();
    const auto ambientRelief = prepareSurfaceRelief(ambientSnapshot, firstRelief, &workQueue);
    const double ambientPrepMilliseconds =
        std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - ambientPrepStarted).count();
    if (!ambientRelief || ambientRelief->planetaryCells != firstRelief->planetaryCells ||
        ambientRelief->baseRevision != firstRelief->baseRevision ||
        ambientRelief->sourceMatterRevision != ambientColumns->revision) {
        std::fprintf(stderr, "[FAIL] DayTimeContinuity: ambient DayTime tick did not preserve baseRevision/cells\n");
        return false;
    }

    // Re-settling on the ambient DayTime relief must stay non-blocking (< 50 ms) without compiling 5 stratified tiles.
    SurfaceExplorer landingProbe = placeSurfaceExplorer({1.0, 0.0, 0.0});
    const auto settleStarted = std::chrono::steady_clock::now();
    settleSurfaceLanding(landingProbe, radiusMeters, *ambientRelief);
    const double settleMilliseconds =
        std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - settleStarted).count();

    bool fullClearedOnAmbient = true;
    const auto ambientRevision = buildVolumetricTerrainCacheRevision(*ambientRelief, 0U);
    const auto evictedAmbient = brickCache.synchronizeRevision(explorer, radiusMeters, ambientRevision,
                                                               ambientRelief.get(), &fullClearedOnAmbient);
    if (fullClearedOnAmbient || !evictedAmbient.empty() || brickCache.residentBrickCount() != 2U) {
        std::fprintf(stderr, "[FAIL] DayTimeContinuity: ambient DayTime tick evicted bricks (full=%d evicted=%zu)\n",
                     static_cast<int>(fullClearedOnAmbient), evictedAmbient.size());
        return false;
    }

    // Registering a localized stratified tile near origin (0, 0) must keep distant brick (512, 512) resident.
    ambientRelief->stratifiedContinuumCache->registerMutableTile(
        volumetricCoreChecks::buildOverhangTestStratifiedTile(explorer, 118.0, 120.2, 123.0));
    bool fullClearedOnTile = true;
    const auto tileRevision = buildVolumetricTerrainCacheRevision(*ambientRelief, 0U);
    const auto evictedOnTile =
        brickCache.synchronizeRevision(explorer, radiusMeters, tileRevision, ambientRelief.get(), &fullClearedOnTile);
    const bool distantBrickPreserved = brickCache.findResidentBrick(probeKeys[1U]) != nullptr;
    if (fullClearedOnTile || !distantBrickPreserved) {
        std::fprintf(stderr,
                     "[FAIL] DayTimeContinuity: localized tile registration cleared distant brick "
                     "(full=%d evicted=%zu distantPreserved=%d)\n",
                     static_cast<int>(fullClearedOnTile), evictedOnTile.size(),
                     static_cast<int>(distantBrickPreserved));
        return false;
    }

    // Macroscopic elevation shift during DayTime must rebuild planetaryCells and bump baseRevision.
    auto upliftedColumns = std::make_shared<simulation::planetColumns::PlanetColumns>(*ambientColumns);
    upliftedColumns->revision += 1U;
    upliftedColumns->elevationMeters[0U] += 25.0;
    auto upliftedSample = std::make_shared<std::remove_cvref_t<decltype(*ambientSample)>>(*ambientSample);
    upliftedSample->columns = upliftedColumns;
    upliftedSample->time.elapsedSeconds.wholeSeconds += 60;
    planetRun::Snapshot upliftedSnapshot = ambientSnapshot;
    upliftedSnapshot.sample = upliftedSample;
    const auto upliftedRelief = prepareSurfaceRelief(upliftedSnapshot, ambientRelief, &workQueue);
    if (!upliftedRelief || upliftedRelief->baseRevision != ambientRelief->baseRevision + 1U ||
        upliftedRelief->planetaryCells == ambientRelief->planetaryCells) {
        std::fprintf(stderr, "[FAIL] DayTimeContinuity: real elevation shift did not bump baseRevision\n");
        return false;
    }

    const bool timingOk = settleMilliseconds < 50.0 && ambientPrepMilliseconds < 50.0;
    std::printf("[volumetric-terrain] daytime-continuity settleMs=%.3f ambientPrepMs=%.3f ambientEvicted=%zu "
                "distantPreserved=%d baseBumpOk=1\n",
                settleMilliseconds, ambientPrepMilliseconds, evictedAmbient.size(),
                static_cast<int>(distantBrickPreserved));
    return timingOk;
}

} // namespace derivean::engine::test::dayTimeContinuity
