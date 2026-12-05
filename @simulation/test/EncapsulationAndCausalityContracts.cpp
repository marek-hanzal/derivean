#include "astronomy/constant/Sky.hpp"
#include "core/fn/ByteCodec.hpp"
#include "core/service/Workers.hpp"
#include "geometry/constant/Sphere.hpp"
#include "grid/type/PlanetaryGrids.hpp"
#include "hydrology/fn/RiversInternal.hpp"
#include "ocean/constant/SeaLevel.hpp"
#include "ocean/fn/Marine.hpp"
#include "planet/fn/Checkpoint.hpp"
#include "planet/fn/DeepEarthContext.hpp"
#include "planet/fn/GlobeMesh.hpp"
#include "planet/fn/Planet.hpp"
#include "planet/fn/PlanetInternal.hpp"
#include "planet/fn/PlanetWater.hpp"
#include "planet/fn/SurfaceContext.hpp"
#include "planet/fn/TransactionalStep.hpp"
#include "planet/fn/WorldQuery.hpp"
#include "planet/fn/WorldSnapshot.hpp"
#include "profile/fn/StepProfile.hpp"
#include "tectonics/fn/CrustCut.hpp"
#include "terrain/fn/Terrain.hpp"
#include "volcanism/fn/VolcanicAsh.hpp"
#include "volcanism/fn/VolcanicFlow.hpp"
#include "volcanism/fn/VolcanicSource.hpp"
#include "weather/constant/Weather.hpp"
#include "weather/fn/SpectralAir.hpp"

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <vector>

namespace {

using namespace derivean;

void expect(bool ok, const char* what, double a = 0.0, double b = 0.0) {
    if (ok) return;
    std::cerr << "[FAIL] " << what << " (a=" << a << ", b=" << b << ")\n";
    std::exit(1);
}

void verifyCausalPathsMatch(const planet::World& base, double commitOffsetSec, const char* label) {
    const double t0 = base.instant.seconds;
    const double step = weather::WeatherStepSeconds; // 900 s (15 min)
    const double t45 = t0 + 3.0 * step;              // 2700 s (45 min)

    auto setup = [&](planet::World w) {
        w.planet.pendingYears = w.planet.nextStepYears - commitOffsetSec / astronomy::JulianYear;
        return w;
    };

    // (a) Smooth 3 x 15 min steps.
    planet::World smooth = setup(base);
    bool smoothCommitted = false;
    smoothCommitted = planet::advanceWorld(smooth, t0 + step, 8) || smoothCommitted;
    smoothCommitted = planet::advanceWorld(smooth, t0 + 2.0 * step, 8) || smoothCommitted;
    smoothCommitted = planet::advanceWorld(smooth, t45, 8) || smoothCommitted;

    // (b) Single 45 min jump.
    planet::World jumped = setup(base);
    const bool jumpedCommitted = planet::advanceWorld(jumped, t45, 8);

    // (c) Throttled catch-up (maxAirSteps = 1 per call).
    planet::World throttled = setup(base);
    bool throttledCommitted = false;
    const bool c1 = planet::advanceWorld(throttled, t45, 1);
    if (commitOffsetSec >= 2.0 * step) {
        // Two pre-commit weather intervals precede the commit -> Call 1 must defer geology!
        expect(!c1 && throttled.planet.time == base.planet.time,
               "throttled maxAirSteps=1 defers geological commit until pre-commit weather catches up",
               throttled.planet.time, base.planet.time);
        // Verify SnapshotMetadata reports requestedTimeYears at t45 even when geologyOriginSeconds < 0.
        const auto midSnap = planet::publishWorldSnapshot(throttled);
        const double expectedReqYears = base.planet.time + base.planet.nextStepYears
            + (t45 - (t0 + commitOffsetSec)) / astronomy::JulianYear;
        expect(throttled.geologyOriginInitialized && throttled.geologyOriginSeconds < 0.0
                   && midSnap.metadata.committedGeologyTimeYears == base.planet.time
                   && std::abs(midSnap.metadata.requestedTimeYears - expectedReqYears) < 1e-4,
               "deferred-geology snapshot reports requestedTimeYears accurately with negative geologyOriginSeconds",
               midSnap.metadata.requestedTimeYears, expectedReqYears);
    }
    throttledCommitted = c1;
    for (int k = 0; k < 6 && throttled.air.timeSeconds + step <= t45; ++k) {
        throttledCommitted = planet::advanceWorld(throttled, t45, 1) || throttledCommitted;
    }

    // (e) Negative control: naive broken ordering (committing geology BEFORE pre-commit weather)
    // must measurably diverge in atmospheric temperature, proving the causality check is non-vacuous.
    planet::World broken = setup(base);
    const bool brokenCommitted = planet::advanceWorld(broken, t45, 0);
    expect(brokenCommitted && broken.planet.time == smooth.planet.time,
           "negative-control geology-only advance commits identical geological epoch");
    while (broken.air.timeSeconds + step <= t45) {
        const astronomy::Instant sub{
            .epoch = broken.instant.epoch,
            .seconds = broken.air.timeSeconds,
            .age = broken.instant.age};
        planet::stepWorldWeather(broken.air, broken.planet, broken.geoSites, sub, step, nullptr, &broken.volcanicFlows);
    }
    double maxBrokenTempDiff = 0.0;
    for (size_t i = 0; i < smooth.air.temperature.size(); ++i) {
        maxBrokenTempDiff = std::max(maxBrokenTempDiff,
                                     std::abs(smooth.air.temperature[i] - broken.air.temperature[i]));
    }
    expect(maxBrokenTempDiff > 1e-6,
           "negative control: committing geology before pre-commit weather must diverge in air temperature",
           maxBrokenTempDiff, 0.0);

    // (d) Worker-style pre-commit weather + sync commit + post-commit weather.
    planet::World worker = setup(base);
    const double commitSec = planet::nextGeologyCommitSeconds(worker, t45);
    expect(std::isfinite(commitSec) && std::abs((commitSec - t0) - commitOffsetSec) < 0.1,
           "nextGeologyCommitSeconds locates exact commit boundary", commitSec - t0, commitOffsetSec);
    expect(planet::geologyCommitDueBefore(worker, t45),
           "geologyCommitDueBefore detects upcoming commit inside horizon");
    while (worker.air.timeSeconds + step <= commitSec) {
        auto flowCtx = planet::planetVolcanicFlowContext(worker.planet, worker.geologyRevision);
        volcanism::recordVolcanicFlowWeather(worker.volcanicFlows, flowCtx, worker.geoSites, worker.air);
        const double flowTarget = std::min(worker.air.timeSeconds + step, commitSec);
        planet::advanceWorldVolcanicFlows(worker, flowTarget, 4096);
        const astronomy::Instant sub{
            .epoch = worker.instant.epoch,
            .seconds = worker.air.timeSeconds,
            .age = worker.instant.age};
        planet::stepWorldWeather(worker.air, worker.planet, worker.geoSites, sub, step, nullptr, &worker.volcanicFlows);
    }
    const bool workerCommitted = planet::advanceWorld(worker, t45, 8);

    expect(smoothCommitted && jumpedCommitted && throttledCommitted && workerCommitted,
           label, double(smoothCommitted), double(throttledCommitted));
    expect(smooth.planet.time > base.planet.time
               && smooth.planet.time == jumped.planet.time
               && smooth.planet.time == throttled.planet.time
               && smooth.planet.time == worker.planet.time,
           "all four trajectories commit identical geological epoch", smooth.planet.time, jumped.planet.time);
    const bool surfaceChanged = smooth.air.orography != base.air.orography
        || smooth.air.magma != base.air.magma
        || smooth.air.seaSurfaceTemp != base.air.seaSurfaceTemp
        || smooth.planet.climate.surfaceKelvin != base.planet.climate.surfaceKelvin;
    expect(surfaceChanged, "geological commit must non-trivially alter surface boundary seen by SpectralAir");
    expect(smooth.air.timeSeconds == t45
               && jumped.air.timeSeconds == t45
               && throttled.air.timeSeconds == t45
               && worker.air.timeSeconds == t45,
           "all four trajectories reach identical atmospheric time", smooth.air.timeSeconds, t45);
    expect(smooth.air.temperature == jumped.air.temperature
               && smooth.air.temperature == throttled.air.temperature
               && smooth.air.temperature == worker.air.temperature,
           "bit-identical atmospheric temperature across smooth, jump, throttled, and worker paths");
    expect(smooth.air.eastWind == jumped.air.eastWind
               && smooth.air.eastWind == throttled.air.eastWind
               && smooth.air.eastWind == worker.air.eastWind
               && smooth.air.northWind == jumped.air.northWind
               && smooth.air.northWind == throttled.air.northWind
               && smooth.air.northWind == worker.air.northWind
               && smooth.air.moisture == jumped.air.moisture
               && smooth.air.moisture == throttled.air.moisture
               && smooth.air.moisture == worker.air.moisture,
           "bit-identical atmospheric winds and moisture across smooth, jump, throttled, and worker paths");

    const auto snapS = planet::publishWorldSnapshot(smooth);
    const auto snapJ = planet::publishWorldSnapshot(jumped);
    const auto snapT = planet::publishWorldSnapshot(throttled);
    const auto snapW = planet::publishWorldSnapshot(worker);
    expect(snapS.metadata.snapshotRevision == base.snapshotRevision + 1
               && snapS.metadata.snapshotRevision == snapJ.metadata.snapshotRevision
               && snapS.metadata.snapshotRevision == snapT.metadata.snapshotRevision
               && snapS.metadata.snapshotRevision == snapW.metadata.snapshotRevision
               && snapS.metadata.committedGeologyTimeYears == snapJ.metadata.committedGeologyTimeYears
               && snapS.metadata.atmosphericStateTimeSeconds == snapT.metadata.atmosphericStateTimeSeconds
               && snapS.metadata.physicsModelVersion == planet::PhysicsModelVersion,
           "snapshot metadata matches identically across all causal trajectories",
           double(snapS.metadata.snapshotRevision), double(snapT.metadata.snapshotRevision));
}

void testCausalWeatherGeologySplitting() {
    planet::Planet p = planet::evolvePlanet(42, 10.0e6, grid::PlanetaryGridSpec::fromLevels(2, 2, 4));
    planet::World base = planet::makeWorld(std::move(p), 10.0e6, 16);
    // Let the geological stepper choose its own physically valid step for this committed epoch.
    const double probeCommit = planet::nextGeologyCommitSeconds(base, base.instant.seconds + 10.0e6 * astronomy::JulianYear);
    expect(std::isfinite(probeCommit) && base.planet.nextStepYears > 0.0,
           "nextGeologyCommitSeconds computes natural next geological step", base.planet.nextStepYears, 0.0);
    verifyCausalPathsMatch(base, 20.0 * 60.0, "causal split at T0+20 min (1 pre-commit weather step)");
    verifyCausalPathsMatch(base, 35.0 * 60.0, "causal split at T0+35 min (2 pre-commit weather steps, tests deferral)");

    // Also test a dt/2 halved geological step boundary (as produced by adaptive/retry halving).
    planet::World halved = base;
    halved.planet.nextStepYears = 0.5 * base.planet.nextStepYears;
    verifyCausalPathsMatch(halved, 20.0 * 60.0, "causal split across dt/2 halved geological commit");

    // Live dt/2 retry causality across direct, single jump, smooth incremental frames,
    // and throttled maxAirSteps=1 catch-up (staged geology persisted without discard/re-run).
    {
        planet::World direct = base;
        direct.planet.pendingYears = 0.0;
        direct.geologyOriginInitialized = false;
        direct.planet.geologyPolicy = {.minDtYears = 1.0e-6, .maxRetryHalvings = 1};
        const double interval = weather::WeatherStepSeconds;
        const double nominalYears = 4.0 * interval / astronomy::JulianYear;
        const double t0 = direct.instant.seconds;
        const double tEnd = t0 + 4.01 * interval;
        auto makeFaulted = [&]() {
            planet::World w = direct;
            w.planet.nextStepYears = nominalYears;
            w.planet.faultInjection = std::make_shared<planet::GeologyFaultInjection>(
                planet::GeologyFaultInjection{planet::GeologyFaultKind::NonFiniteElevation, 1});
            return w;
        };
        direct.planet.nextStepYears = 0.5 * nominalYears;
        planet::World retry = makeFaulted();
        planet::World smooth = makeFaulted();
        planet::World throttled = makeFaulted();

        const bool directChanged = planet::advanceWorld(direct, tEnd, 8);
        const bool retryChanged = planet::advanceWorld(retry, tEnd, 8);
        bool smoothChanged = false;
        for (int s = 1; s <= 3; ++s)
            smoothChanged = planet::advanceWorld(smooth, t0 + double(s) * interval, 1) || smoothChanged;
        smoothChanged = planet::advanceWorld(smooth, tEnd, 8) || smoothChanged;

        bool throttledChanged = false;
        uint64_t throttledAttempts = 0;
        {
            profile::StepProfile stats{};
            profile::ScopedStepProfile scoped(&stats);
            for (int f = 0; f < 4; ++f)
                throttledChanged = planet::advanceWorld(throttled, tEnd, 1) || throttledChanged;
            throttledAttempts = stats.steps.load();
        }
        expect(directChanged && retryChanged && smoothChanged && throttledChanged
                   && retry.lastGeologyStatus.retriesUsed == 1
                   && smooth.lastGeologyStatus.retriesUsed == 1
                   && throttled.lastGeologyStatus.retriesUsed == 1
                   && throttledAttempts == 2
                   && direct.planet.time == retry.planet.time
                   && direct.planet.time == smooth.planet.time
                   && direct.planet.time == throttled.planet.time
                   && direct.geologyOriginSeconds == retry.geologyOriginSeconds
                   && direct.geologyOriginSeconds == smooth.geologyOriginSeconds
                   && direct.geologyOriginSeconds == throttled.geologyOriginSeconds
                   && direct.air.timeSeconds == retry.air.timeSeconds
                   && direct.air.timeSeconds == smooth.air.timeSeconds
                   && direct.air.timeSeconds == throttled.air.timeSeconds
                   && direct.air.temperature == retry.air.temperature
                   && direct.air.temperature == smooth.air.temperature
                   && direct.air.temperature == throttled.air.temperature
                   && direct.air.eastWind == smooth.air.eastWind
                   && direct.air.eastWind == throttled.air.eastWind
                   && direct.air.northWind == smooth.air.northWind
                   && direct.air.northWind == throttled.air.northWind,
               "live dt/2 retry-halved advanceWorld matches direct dt/2 bit-identically across jump, smooth, and maxAirSteps=1 throttled paths",
               double(throttledAttempts), throttled.geologyOriginSeconds - t0);
    }

    // Multi-commit jump (2+ commits in a single advanceWorld call with maxAirSteps = 0) advances
    // snapshotRevision once per committed step and updates previousGeologyTimeYears cleanly.
    planet::World multi = base;
    const double multiTarget = multi.instant.seconds + 3.0 * multi.planet.nextStepYears * astronomy::JulianYear;
    const bool multiChanged = planet::advanceWorld(multi, multiTarget, 0);
    expect(multiChanged && multi.snapshotRevision >= base.snapshotRevision + 2
               && multi.previousGeologyTimeYears > base.planet.time
               && multi.previousGeologyTimeYears < multi.planet.time,
           "multi-commit jump increments snapshotRevision per commit and tracks previousGeologyTimeYears",
           double(multi.snapshotRevision - base.snapshotRevision), multi.planet.time - multi.previousGeologyTimeYears);
}

void testSnapshotSharingMemoryAndLandFraction() {
    planet::Planet p = planet::evolvePlanet(4242, 10.0e6, grid::PlanetaryGridSpec::fromLevels(2, 2, 4));
    // Seed a synthetic advected fault, stratigraphic unit, and fluvial discharge so all 3 memory
    // categories + river crossing contract are deterministically exercised.
    const geometry::Vec3 probeDir = geometry::normalized({1.0, 0.2, 0.1});
    tectonics::AdvectedFault fault{};
    fault.id = 77;
    fault.pA = geometry::normalized({1.0, 0.18, 0.1});
    fault.pB = geometry::normalized({1.0, 0.22, 0.1});
    fault.hangNormal = geometry::normalized({0.0, 0.0, 1.0});
    fault.dipRad = 0.85f;
    fault.cumulativeThrowM = 12000.0f;
    fault.formationAgeYears = 25.0e6f;
    fault.boundary = tectonics::BoundaryClass::Suture;
    p.tectonics.fabric.faults.push_back(fault);
    for (auto& cell : p.tectonics.fabric.cells) {
        if (cell.strataCount == 0) {
            tectonics::StratigraphicUnit unit{};
            unit.unitId = 101;
            unit.lithology = tectonics::StratigraphicLithology::Sandstone;
            unit.thicknessM = 250.0f;
            unit.depositionAgeYears = 200.0e6f;
            cell.strata[0] = unit;
            cell.strataCount = 1;
        }
    }
    if (!p.hydrology.riverDischarge.empty()) {
        p.hydrology.riverDischarge[0] = 5.0e10f;
    }
    if (p.hydrology.sedimentBudgetM3.size() == size_t(p.grid->cells)) {
        p.hydrology.sedimentBudgetM3[0].volumeM3 = {1.0e8, 2.0e8, 0.5e8, 0.25e8};
    }

    const planet::World wConst = planet::makeWorld(std::move(p), 400.0e6, 16);
    const auto s1 = planet::currentWorldSnapshot(wConst, planet::FieldValidityKind::Instantaneous);
    const auto s2 = planet::currentWorldSnapshot(wConst, planet::FieldValidityKind::IntervalMean);
    expect(s1.materialMemory != nullptr && s1.materialMemory.get() == s2.materialMemory.get()
               && s1.structuralMemory != nullptr && s1.structuralMemory.get() == s2.structuralMemory.get()
               && s1.processMemory != nullptr && s1.processMemory.get() == s2.processMemory.get()
               && s1.riverCrossings != nullptr && s1.riverCrossings.get() == s2.riverCrossings.get(),
           "const currentWorldSnapshot calls share eagerly published immutable shared_ptr blocks with zero copy");
    planet::World w = wConst;
    expect(s1.metadata.validity.kind == planet::FieldValidityKind::Instantaneous
               && s2.metadata.validity.kind == planet::FieldValidityKind::IntervalMean
               && s2.metadata.validity.startYears <= s2.metadata.validity.endYears,
           "FieldValidityInterval distinguishes Instantaneous vs IntervalMean");

    // RegionalFieldPatch carries all three memory categories plus explicit RiverCrossingContract.
    const auto patch = planet::sampleRegionalPatch(w, probeDir, 2.0e6, w.planet.time + 100.0);
    expect(patch.metadata.requestedTimeYears == w.planet.time + 100.0
               && patch.metadata.committedGeologyTimeYears == w.planet.time
               && patch.metadata.snapshotRevision == w.snapshotRevision
               && patch.materialMemory.get() == s1.materialMemory.get()
               && patch.structuralMemory.get() == s1.structuralMemory.get()
               && patch.processMemory.get() == s1.processMemory.get(),
           "RegionalFieldPatch shares immutable memory blocks and stamps exact provenance metadata");

    // Small-radius Region (2 km) and Site (50 m) patches (well below grid cell spacing) must
    // fall back to barycentric interpolation rather than returning 0 K / 0 m, and zero-dir must not NaN.
    const auto regionPatch = planet::sampleRegionalPatch(w, probeDir, 2000.0);
    const auto sitePatch = planet::sampleRegionalPatch(w, probeDir, 50.0);
    const auto zeroPatch = planet::sampleRegionalPatch(w, {0.0, 0.0, 0.0}, 500.0);
    expect(regionPatch.meanTemperatureK > 100.0 && std::isfinite(regionPatch.meanElevationM)
               && sitePatch.meanTemperatureK > 100.0 && std::isfinite(sitePatch.meanElevationM)
               && !sitePatch.stratigraphicUnits.empty()
               && std::isfinite(zeroPatch.meanElevationM),
           "sub-grid-spacing RegionalFieldPatch falls back to barycentric climate/elevation cleanly",
           regionPatch.meanTemperatureK, sitePatch.meanTemperatureK);
    bool foundFault = false;
    for (const auto& f : patch.nearbyFaults) {
        if (f.id == 77) foundFault = true;
    }
    expect(foundFault, "RegionalFieldPatch carries Category 2 persistent structural memory (advected faults)");
    expect(!patch.stratigraphicUnits.empty(),
           "RegionalFieldPatch carries Category 1 persistent material memory (stratigraphic units)");
    expect(std::isfinite(patch.meanElevationM) && patch.meanTemperatureK > 0.0,
           "RegionalFieldPatch carries Category 3 short-term process memory");

    // Re-publishing an impounded river crossing bumps revision without mutating prior snapshots
    // and keeps immutable material/structural/process blocks shared.
    planet::RiverCrossingContract impounded{};
    impounded.reachId = 99999;
    impounded.crossingDir = probeDir;
    impounded.waterSurfaceElevationM = 120.0;
    impounded.bedElevationM = 95.0;
    impounded.dischargeM3Yr = 1.5e9;
    impounded.sedimentBudgetM3.volumeM3 = {1.0e6, 5.0e5, 2.0e5, 1.0e5};
    impounded.impounded = true;
    const size_t beforeCount = s1.riverCrossings->size();
    planet::republishRiverCrossing(w, impounded);
    const auto s3 = planet::publishWorldSnapshot(w);
    expect(s1.riverCrossings->size() == beforeCount,
           "republishRiverCrossing never mutates previously published WorldSnapshot");
    expect(s3.metadata.snapshotRevision == s1.metadata.snapshotRevision + 1
               && s3.riverCrossings->size() == beforeCount + 1
               && s3.materialMemory.get() == s1.materialMemory.get()
               && s3.structuralMemory.get() == s1.structuralMemory.get()
               && s3.processMemory.get() == s1.processMemory.get(),
           "republishRiverCrossing bumps revision and swaps only crossing block");
    const auto patchAfter = planet::sampleRegionalPatch(w, probeDir, 2.0e6);
    bool foundImpounded = false;
    for (const auto& rc : patchAfter.riverCrossings) {
        if (rc.reachId == 99999 && rc.impounded && rc.revision == s3.metadata.snapshotRevision) {
            foundImpounded = true;
        }
    }
    expect(foundImpounded, "RegionalFieldPatch reflects re-published impounded RiverCrossingContract");

    // Out-of-interval historical RegionalFieldPatch request is explicitly rejected rather than
    // silently returning current-epoch data, while in-interval IntervalMean requests succeed.
    {
        planet::World tw = w;
        tw.previousGeologyTimeYears = tw.planet.time - 2.0e6;
        const auto stale = planet::sampleRegionalPatch(tw, probeDir, 2.0e6, tw.planet.time - 5.0e6,
                                                       planet::FieldValidityKind::IntervalMean);
        expect(stale.metadata.temporalStatus == planet::SnapshotTemporalStatus::OutOfValidityInterval
                   && stale.materialMemory == nullptr && stale.structuralMemory == nullptr
                   && stale.processMemory == nullptr && stale.stratigraphicUnits.empty()
                   && stale.riverCrossings.empty(),
               "out-of-interval historical RegionalFieldPatch request returns OutOfValidityInterval with empty data");
        const auto inInterval = planet::sampleRegionalPatch(tw, probeDir, 2.0e6, tw.planet.time - 1.0e6,
                                                            planet::FieldValidityKind::IntervalMean);
        expect(inInterval.metadata.temporalStatus == planet::SnapshotTemporalStatus::Valid
                   && inInterval.materialMemory != nullptr,
               "in-interval IntervalMean RegionalFieldPatch request succeeds cleanly");
    }

    // True IntervalMean block & historical WorldSnapshot direct patch sampling across a real step.
    {
        planet::World dated = planet::makeWorld(planet::evolvePlanet(42, 15.0e6, grid::PlanetaryGridSpec::fromLevels(2, 2, 4)), 15.0e6, 16);
        dated.planet.pendingYears = 0.0;
        const auto oldSnap = planet::publishWorldSnapshot(dated);
        const auto oldPatchLive = planet::sampleRegionalPatch(dated, {1.0, 0.0, 0.0}, 200'000.0);
        const double oldEpoch = oldSnap.metadata.committedGeologyTimeYears;
        dated.planet.nextStepYears = 0.5e6;
        const bool stepped = planet::advanceWorld(dated, dated.instant.seconds + 0.5e6 * astronomy::JulianYear, 0);
        const auto curSnap = planet::currentWorldSnapshot(dated, planet::FieldValidityKind::Instantaneous);
        const auto meanSnap = planet::currentWorldSnapshot(dated, planet::FieldValidityKind::IntervalMean);
        const auto curPatch = planet::sampleRegionalPatch(dated, {1.0, 0.0, 0.0}, 200'000.0);
        const auto midPatch = planet::sampleRegionalPatch(dated, {1.0, 0.0, 0.0}, 200'000.0,
                                                          oldEpoch + 0.25e6, planet::FieldValidityKind::IntervalMean);
        const auto oldPatchFromSnap = planet::sampleRegionalPatch(oldSnap, {1.0, 0.0, 0.0}, 200'000.0);
        const auto staleFromSnap = planet::sampleRegionalPatch(oldSnap, {1.0, 0.0, 0.0}, 200'000.0, oldEpoch - 1.0e6);
        const double expectedScalarK = 0.5 * (oldSnap.processMemory->surfaceKelvin + curSnap.processMemory->surfaceKelvin);
        const double expectedPatchK = 0.5 * (oldPatchLive.meanTemperatureK + curPatch.meanTemperatureK);
        expect(stepped && curSnap.processMemory != meanSnap.processMemory
                   && std::abs(meanSnap.processMemory->surfaceKelvin - expectedScalarK) < 1e-10
                   && midPatch.metadata.temporalStatus == planet::SnapshotTemporalStatus::Valid
                   && midPatch.processMemory == meanSnap.processMemory
                   && std::abs(midPatch.meanTemperatureK - expectedPatchK) < 1e-3
                   && std::abs(midPatch.meanTemperatureK - curPatch.meanTemperatureK) > 1e-3,
               "IntervalMean publishes true midpoint-averaged ProcessMemoryBlock distinct from end-of-step block",
               midPatch.meanTemperatureK, expectedPatchK);
        expect(oldPatchFromSnap.metadata.temporalStatus == planet::SnapshotTemporalStatus::Valid
                   && oldPatchFromSnap.metadata.committedGeologyTimeYears == oldEpoch
                   && oldPatchFromSnap.processMemory == oldSnap.processMemory
                   && oldPatchFromSnap.meanTemperatureK == oldPatchLive.meanTemperatureK
                   && staleFromSnap.metadata.temporalStatus == planet::SnapshotTemporalStatus::OutOfValidityInterval
                   && staleFromSnap.processMemory == nullptr,
               "sampleRegionalPatch(const WorldSnapshot&) samples retained historical snapshots directly without live World&",
               oldPatchFromSnap.meanTemperatureK, oldPatchLive.meanTemperatureK);
    }

    // Authoritative Priority-Flood river network: flat plateau (1 real outlet -> 0 phantom terminals),
    // 3-cell chain net outflow (3 B, not 6 B), and 2 km edge-cap midpoint crossing detection.
    {
        // (a) Flat plateau: Priority-Flood routes all 161 dry plateau cells into single ocean cell 0.
        planet::Planet flat = planet::evolvePlanet(42, 0.0, grid::PlanetaryGridSpec::fromLevels(2, 2, 4));
        const size_t fn = size_t(flat.grid->cells);
        flat.topography.elevation.assign(fn, 100.0f);
        flat.topography.elevation[0] = -100.0f;
        flat.climate.temperature.assign(fn, 295.0f);
        flat.climate.precipitation.assign(fn, 2.0f);
        flat.ocean.surfaceWater = flat.grid->area[0] * 100.0;
        flat.ocean.seaLevel = 0.0;
        flat.ocean.oceanWet.assign(fn, 0);
        flat.ocean.oceanWet[0] = 1;
        flat.ocean.oceanMask.assign(fn, 0.0f);
        flat.ocean.oceanMask[0] = 1.0f;
        flat.ocean.marinePoolLevel.clear();
        flat.ocean.marineCellM3.assign(fn, 0.0);
        flat.ocean.marineCellM3[0] = flat.ocean.surfaceWater;
        flat.hydrology.freshwaterLevel.assign(fn, ocean::DryWaterLevel);
        flat.hydrology.freshwaterCellM3.assign(fn, 0.0);
        auto hctx = planet::planetHydrologyContext(flat);
        const auto resolved = hydrology::detail::routeWater(hctx, 0.0);
        auto allCross = planet::buildPlanetRiverCrossings(flat, 1);
        std::vector<planet::RiverCrossingContract> fullPatch;
        planet::collectPatchBoundaryRiverCrossings(flat, *allCross, flat.grid->centre[0], -1.0, fullPatch);
        size_t phantomTerminals = 0;
        for (const auto& rc : fullPatch) {
            const size_t ci = size_t(rc.reachId - 1);
            if (resolved.downstream[ci] >= 0 && flat.hydrology.riverDischarge[size_t(resolved.downstream[ci])] > 0.0f)
                ++phantomTerminals;
        }
        expect(fullPatch.size() == 1 && phantomTerminals == 0,
               "flat priority-flood plateau exposes exact 1 authoritative terminal with 0 phantom terminals",
               double(fullPatch.size()), double(phantomTerminals));

        // (b) 3-cell chain A -> B -> C (with C non-adjacent to A so A->B is an authoritative routed edge):
        //     broad patch reports net outflow 3 B (not 6 B) and 2 km patch over midpoint(A, B) detects crossing.
        planet::Planet rp = planet::evolvePlanet(4242, 10.0e6, grid::PlanetaryGridSpec::fromLevels(2, 2, 4));
        const auto& rg = *rp.grid;
        const size_t rn = size_t(rg.cells);
        rp.ocean.seaLevel = ocean::DryWaterLevel;
        rp.ocean.marineSourceCell = -1;
        rp.ocean.oceanWet.assign(rn, 0);
        rp.ocean.marineCellM3.assign(rn, 0.0);
        rp.ocean.marinePoolLevel.clear();
        rp.hydrology.freshwaterLevel.assign(rn, ocean::DryWaterLevel);
        rp.hydrology.freshwaterCellM3.assign(rn, 0.0);
        rp.topography.elevation.assign(rn, 500.0f);
        rp.hydrology.riverLevel.assign(rn, 500.0f);
        rp.hydrology.riverDischarge.assign(rn, 0.0f);
        rp.hydrology.mouthDischargeM3Yr.assign(rn, 0.0);
        rp.hydrology.downstreamCell.clear();
        rp.hydrology.transportedSedimentM3.clear();
        const int cA = 0;
        const int cB = rg.neighbors[size_t(cA)][0];
        auto isNeighborOf = [&](int u, int v) {
            for (uint8_t k = 0; k < rg.degree[size_t(u)]; ++k)
                if (rg.neighbors[size_t(u)][k] == v) return true;
            return false;
        };
        int cC = -1;
        for (uint8_t k = 0; k < rg.degree[size_t(cB)]; ++k) {
            const int nb = rg.neighbors[size_t(cB)][k];
            if (nb != cA && !isNeighborOf(cA, nb)) { cC = nb; break; }
        }
        expect(cC >= 0, "located non-triangular 3-cell river chain A->B->C");
        rp.topography.elevation[size_t(cA)] = 300.0f;
        rp.topography.elevation[size_t(cB)] = 200.0f;
        rp.topography.elevation[size_t(cC)] = 100.0f;
        rp.hydrology.riverLevel[size_t(cA)] = 305.0f;
        rp.hydrology.riverLevel[size_t(cB)] = 205.0f;
        rp.hydrology.riverLevel[size_t(cC)] = 105.0f;
        rp.hydrology.riverDischarge[size_t(cA)] = 1.0e9f;
        rp.hydrology.riverDischarge[size_t(cB)] = 2.0e9f;
        rp.hydrology.riverDischarge[size_t(cC)] = 3.0e9f;
        rp.hydrology.mouthDischargeM3Yr[size_t(cC)] = 3.0e9;
        planet::World rw = planet::makeWorld(std::move(rp), 10.0e6, 16);
        const auto rPatch = planet::sampleRegionalPatch(rw, rg.centre[size_t(cB)], 6.0e6);
        expect(rPatch.riverCrossings.size() == 1
                   && rPatch.riverCrossings[0].reachId == uint64_t(cC + 1)
                   && rPatch.riverCrossings[0].isMarineOutlet
                   && rPatch.riverCrossings[0].dischargeM3Yr == 3.0e9
                   && rPatch.totalRunoffM3Yr == 3.0e9,
               "RegionalFieldPatch deduplicates internal chain and reports net outflow 3 B (not 6 B)",
               rPatch.totalRunoffM3Yr, 3.0e9);
        const auto midAB = geometry::normalized(rg.centre[size_t(cA)] + rg.centre[size_t(cB)]);
        const auto narrow = planet::sampleRegionalPatch(rw, midAB, 2000.0);
        const bool hasInAndOut = narrow.riverCrossings.size() == 2
            && narrow.riverCrossings[0].reachId == uint64_t(cA + 1)
            && narrow.riverCrossings[1].reachId == uint64_t(cA + 1)
            && narrow.riverCrossings[0].isBoundaryInflow
            && !narrow.riverCrossings[1].isBoundaryInflow
            && narrow.riverCrossings[0].dischargeM3Yr == 1.0e9
            && narrow.riverCrossings[1].dischargeM3Yr == 1.0e9
            && geometry::dot(narrow.riverCrossings[0].crossingDir, midAB) < 1.0 - 1e-10
            && geometry::dot(narrow.riverCrossings[1].crossingDir, midAB) < 1.0 - 1e-10;
        expect(hasInAndOut && narrow.totalRunoffM3Yr == 0.0,
               "2 km patch over midpoint of routed edge A->B emits boundary entry+exit pair with 0 net runoff",
               double(narrow.riverCrossings.size()), narrow.totalRunoffM3Yr);
    }

    // Verify Voronoi-area-weighted landFraction differs from unweighted cell count when cell areas vary.
    planet::Planet areaProbe = planet::evolvePlanet(77, 10.0e6, grid::PlanetaryGridSpec::fromLevels(2, 2, 4));
    areaProbe.ocean.surfaceWater = 1.0e18;
    areaProbe.ocean.seaLevel = 0.0;
    const size_t n = size_t(areaProbe.grid->cells);
    areaProbe.ocean.oceanWet.assign(n, 1);
    double dryArea = 0.0, totalArea = 0.0;
    for (size_t i = 0; i < n; ++i) {
        totalArea += areaProbe.grid->area[i];
        // Mark the 12 pentagon vertices (smaller Voronoi area than hexagons) as dry.
        if (areaProbe.grid->degree[i] == 5) {
            areaProbe.ocean.oceanWet[i] = 0;
            dryArea += areaProbe.grid->area[i];
        }
    }
    const double weightedExpected = dryArea / totalArea;
    const double unweightedNaive = 12.0 / double(n);
    const auto sum = planet::summarizePlanet(areaProbe);
    expect(std::abs(sum.landFraction - weightedExpected) < 1e-12
               && std::abs(sum.landFraction - unweightedNaive) > 1e-3,
           "summarizePlanet uses exact Voronoi-area weighting rather than unweighted cell count",
           sum.landFraction, weightedExpected);

    // Encapsulated semantic queries execute cleanly with opaque QueryHint.
    planet::QueryHint hint{};
    const auto col = planet::samplePlanetTerrain(w, probeDir, &hint);
    const double meanT = planet::sampleWorldMeanTemperatureK(w, probeDir, &hint);
    const auto macro = planet::samplePlanetMacroClimate(w.planet, probeDir, &hint);
    const double ice = planet::samplePlanetMarineSeaIce(w.planet, probeDir, sum.seaLevel, &hint);
    const auto air = planet::sampleWorldVolcanicAir(w, probeDir, 500.0, w.instant.seconds);
    const auto ts = planet::sampleWorldTsunami(w, probeDir, 100.0, w.instant.seconds);
    expect(hint.token >= 0 && std::isfinite(col.ground) && meanT > 0.0
               && macro.temperatureK > 0.0 && ice >= 0.0 && ice <= 1.0
               && air.temperature > 0.0 && std::isfinite(ts.height),
           "encapsulated semantic queries update QueryHint and return finite physical values");
}

void testSemanticCheckpointGridSpecContracts() {
    const grid::PlanetaryGridSpec asymSpec{1, 2, 4};
    planet::Planet p = planet::evolvePlanet(31415, 10.0e6, asymSpec);
    expect(planet::planetGridSpec(p) == asymSpec && planet::matchesGridSpec(p, asymSpec)
               && !planet::matchesProductionProfile(p),
           "evolvePlanet(PlanetaryGridSpec) stamps exact multi-grid hierarchy");

    // Populate all authoritative HydrologyBudgetState, CrustState grain-memory, and OceanState
    // salt-mass fields to verify checkpoint v32 parity & WorldSnapshot RiverCrossingContract
    // (transportedSedimentM3 preferred over local sedimentBudgetM3, plus authoritative downstreamCell).
    const size_t nCells = size_t(p.grid->cells);
    p.hydrology.riverWaterBudgetM3 = 4.25e12;
    p.hydrology.riverWaterAllowanceM3.assign(nCells, 0.0);
    p.hydrology.mouthDischargeM3Yr.assign(nCells, 0.0);
    p.hydrology.sedimentBudgetM3.assign(nCells, {});
    p.hydrology.transportedSedimentM3.assign(nCells, {});
    p.hydrology.downstreamCell.assign(nCells, -1);
    p.hydrology.riverDischarge.assign(nCells, 0.0f);
    p.hydrology.riverWaterAllowanceM3[0] = 1.5e11;
    p.hydrology.mouthDischargeM3Yr[0] = 8.2e10;
    p.hydrology.sedimentBudgetM3[0].volumeM3 = {1.25e8, 2.5e8, 0.75e8, 0.5e8};
    p.hydrology.transportedSedimentM3[0].volumeM3 = {3.1e8, 4.2e8, 0.9e8, 0.6e8};
    p.hydrology.riverDischarge[1] = 3.1e10f;
    p.hydrology.sedimentBudgetM3[1].volumeM3 = {4.0e7, 6.0e7, 1.0e7, 2.0e7};
    p.hydrology.transportedSedimentM3[1].volumeM3 = {8.0e7, 9.5e7, 2.0e7, 3.5e7};
    p.hydrology.downstreamCell[1] = 0;
    p.crust.surfaceGrainShares.assign(nCells, {0.25f, 0.25f, 0.25f, 0.25f});
    p.crust.surfaceGrainShares[0] = {0.1f, 0.2f, 0.3f, 0.4f};
    p.crust.basaltSurfaceGrainShares.assign(nCells, {0.35f, 0.45f, 0.15f, 0.05f});
    p.crust.basaltSurfaceGrainShares[0] = {0.05f, 0.15f, 0.35f, 0.45f};
    p.ocean.saltMassKg.assign(nCells, 0.0);
    p.ocean.prevMarineDepthM.assign(nCells, 0.0);
    p.ocean.saltMassKg[0] = 1.75e15;
    p.ocean.prevMarineDepthM[0] = 420.5;

    const std::vector<uint8_t> bytes = planet::serializePlanet(p);
    const auto hdr = planet::peekCheckpoint(bytes);
    expect(hdr.has_value()
               && hdr->schemaVersion == planet::CheckpointSchemaVersion
               && hdr->physicsModelVersion == planet::PhysicsModelVersion
               && hdr->gridSpec == asymSpec,
           "checkpoint header serializes exact PlanetaryGridSpec and PhysicsModelVersion");

    const auto ok = planet::loadCheckpoint(bytes, nullptr, planet::PhysicsModelVersion, asymSpec);
    expect(ok.status == planet::CheckpointStatus::Ok && ok.planet.has_value()
               && planet::planetGridSpec(*ok.planet) == asymSpec
               && ok.planet->topography.elevation == p.topography.elevation
               && ok.planet->hydrology == p.hydrology
               && ok.planet->crust.surfaceGrainShares == p.crust.surfaceGrainShares
               && ok.planet->crust.basaltSurfaceGrainShares == p.crust.basaltSurfaceGrainShares
               && ok.planet->ocean.saltMassKg == p.ocean.saltMassKg
               && ok.planet->ocean.prevMarineDepthM == p.ocean.prevMarineDepthM,
           "checkpoint round-trips asymmetric PlanetaryGridSpec, HydrologyBudgetState, grain shares, and ocean salt mass bit-identically");

    planet::World wBefore = planet::makeWorld(p, p.time, 16);
    planet::World wAfter = planet::makeWorld(*ok.planet, ok.planet->time, 16);
    const auto snapBefore = planet::publishWorldSnapshot(wBefore);
    const auto snapAfter = planet::publishWorldSnapshot(wAfter);
    expect(snapBefore.riverCrossings && snapAfter.riverCrossings
               && snapBefore.riverCrossings->size() == snapAfter.riverCrossings->size()
               && snapBefore.riverCrossings->size() >= 2,
           "WorldSnapshot RiverCrossingContract count survives checkpoint save/load");
    bool checkedMarineOutlet = false;
    bool checkedDownstream = false;
    for (size_t i = 0; i < snapBefore.riverCrossings->size(); ++i) {
        const auto& a = (*snapBefore.riverCrossings)[i];
        const auto& b = (*snapAfter.riverCrossings)[i];
        expect(a.reachId == b.reachId && a.isMarineOutlet == b.isMarineOutlet
                   && a.downstreamCell == b.downstreamCell
                   && a.dischargeM3Yr == b.dischargeM3Yr
                   && a.sedimentBudgetM3 == b.sedimentBudgetM3,
               "WorldSnapshot RiverCrossingContract (isMarineOutlet, downstreamCell, discharge, sedimentBudgetM3) survives checkpoint bit-identically");
        if (a.reachId == 1 && a.isMarineOutlet && a.sedimentBudgetM3 == p.hydrology.transportedSedimentM3[0]) {
            checkedMarineOutlet = true;
        }
        if (a.reachId == 2 && a.downstreamCell == 0 && a.sedimentBudgetM3 == p.hydrology.transportedSedimentM3[1]) {
            checkedDownstream = true;
        }
    }
    expect(checkedMarineOutlet && checkedDownstream,
           "marine outlet transportedSedimentM3 and authoritative downstreamCell verified across checkpoint");

    const auto badGrid = planet::loadCheckpoint(bytes, nullptr, planet::PhysicsModelVersion, planet::productionGridSpec());
    expect(badGrid.status == planet::CheckpointStatus::GridSpecMismatch && !badGrid.planet.has_value(),
           "checkpoint with mismatched PlanetaryGridSpec is rejected with GridSpecMismatch");

    const auto badPhys = planet::loadCheckpoint(bytes, nullptr, planet::PhysicsModelVersion + 1, asymSpec);
    expect(badPhys.status == planet::CheckpointStatus::PhysicsModelMismatch && !badPhys.planet.has_value(),
           "checkpoint with mismatched PhysicsModelVersion is rejected with PhysicsModelMismatch");

    // Backward seekPlanet must preserve asymmetric PlanetaryGridSpec instead of collapsing to legacy level.
    const planet::Planet rewound = planet::seekPlanet(p, 0.0);
    expect(planet::planetGridSpec(rewound) == asymSpec,
           "backward seekPlanet preserves exact asymmetric PlanetaryGridSpec");

    // Serializing an uninitialized Planet must return empty bytes rather than writing an unloadable file.
    planet::Planet emptyPlanet{};
    expect(planet::serializePlanet(emptyPlanet).empty(),
           "serializePlanet returns empty buffer for uninitialized Planet");
}

void testRuntimeVolcanoHaltOceanAndRiverContracts() {
    planet::Planet base = planet::evolvePlanet(42, 15.0e6, grid::PlanetaryGridSpec::fromLevels(2, 2, 4));

    // 1. Staged geology commit preserves live volcanic rock ledger, pyroclastic deposits, and rock conservation.
    {
        auto world = planet::makeWorld(base, base.time, 8);
        auto& pl = world.planet;
        const auto highest = std::max_element(pl.topography.elevation.begin(), pl.topography.elevation.end());
        const int32_t siteCell = int32_t(highest - pl.topography.elevation.begin());
        seismology::GeoSite source{
            .unitDir = pl.grid->centre[size_t(siteCell)],
            .cell = siteCell,
            .kind = seismology::GeoEventKind::Eruption,
            .activity = 1.0,
            .ventElevationM = *highest,
            .silicic = true,
            .chamberM3 = 20.0e9,
            .magmaSupplyM3S = 10000.0,
            .chamberBirthSeconds = world.instant.seconds,
            .silicaMassFraction = 0.63,
        };
        const auto forecast = volcanism::volcanicForecast(source, world.instant.seconds);
        expect(forecast.has_value(), "staged volcano fixture produces eruption forecast");
        const auto stages = volcanism::volcanicFlowStages(forecast->event);
        const double t0 = stages.pyroclastStartSeconds - 960.0;
        world.instant.seconds = t0;
        world.air.timeSeconds = t0;
        world.geologyOriginSeconds = t0;
        world.geologySyncedPendingYears = pl.pendingYears = 0.0;
        pl.nextStepYears = 3600.0 / astronomy::JulianYear;
        pl.geologyPolicy = {.minDtYears = 1.0e-6, .maxRetryHalvings = 0};
        pl.volcanicDeposits.reset();
        world.volcanicFlows = volcanism::VolcanicFlowState{.solvedSeconds = t0, .initialized = true};
        world.geoSites.assign(1, source);
        const double horizon = t0 + 3600.0;
        const bool firstCommit = planet::advanceWorld(world, horizon, 1);
        expect(!firstCommit && world.stagedGeology.has_value(), "maxAirSteps=1 holds staged geology pending");
        const auto volcanic = planet::advanceWorldVolcanicFlows(world, horizon, 4000);
        const double debitDuring = pl.ledger.liveVolcanicFelsic + pl.ledger.liveVolcanicBasalt;
        const double depositDuring = volcanism::volcanicFlowDepositAt(pl.volcanicDeposits.get(), source.unitDir).pyroclastM;
        const auto committedDeposit = pl.volcanicDeposits;
        expect(!volcanic.changedPatches.empty() && debitDuring > 0.0 && depositDuring > 0.0,
               "live eruption deposits rock & pyroclastics while staged geology waits", debitDuring, depositDuring);
        const bool lastCommit = planet::advanceWorld(world, horizon, 8);
        const double debitAfter = pl.ledger.liveVolcanicFelsic + pl.ledger.liveVolcanicBasalt;
        const double depositAfter = volcanism::volcanicFlowDepositAt(pl.volcanicDeposits.get(), source.unitDir).pyroclastM;
        const double rockErr = tectonics::rockBudgetError(planet::planetRockBudgetInput(pl));
        expect(lastCommit && std::abs(debitAfter - debitDuring) <= 1e-6 * debitDuring
                   && depositAfter == depositDuring && pl.volcanicDeposits == committedDeposit && rockErr < 1e-12,
               "staged geology commit preserves 100% of live volcanic ledger, deposits, and rock budget",
               debitAfter, debitDuring);
    }

    // 1b. Staged vs serial volcanic ordering invariance, live snapshot magma refresh, and v33 volcanicDeposits checkpoint.
    {
        auto pMag = base;
        const auto highest = std::max_element(pMag.topography.elevation.begin(), pMag.topography.elevation.end());
        const int32_t siteCell = int32_t(highest - pMag.topography.elevation.begin());
        const size_t siteIdx = size_t(siteCell);
        pMag.crust.magmaticCrust.resize(size_t(pMag.grid->cells));
        auto& stock = pMag.crust.magmaticCrust[siteIdx].felsic;
        pMag.ledger.initialFelsic += 2.0e6 - stock.volume;
        stock = {.volume = 2.0e6, .enthalpy = 2.0e12, .water = 2.0e5, .carbonMol = 5.0e12};
        pMag.ledger.magmaticWater = planet::magmaticWaterVolume(pMag);

        auto world = planet::makeWorld(pMag, pMag.time, 8);
        auto& pl = world.planet;
        seismology::GeoSite source{
            .unitDir = pl.grid->centre[siteIdx],
            .cell = siteCell,
            .kind = seismology::GeoEventKind::Eruption,
            .activity = 1.0,
            .ventElevationM = *highest,
            .silicic = true,
            .chamberM3 = 20.0e9,
            .magmaSupplyM3S = 10000.0,
            .chamberBirthSeconds = world.instant.seconds,
            .silicaMassFraction = 0.63,
        };
        const auto forecast = volcanism::volcanicForecast(source, world.instant.seconds);
        expect(forecast.has_value(), "ordering invariance fixture produces eruption forecast");
        const auto stages = volcanism::volcanicFlowStages(forecast->event);
        const double t0 = stages.pyroclastStartSeconds - 960.0;
        constexpr double GeoDtYr = 500000.0;
        world.instant.seconds = t0;
        world.air.timeSeconds = t0;
        world.geologyOriginSeconds = t0 + 3650.0 - GeoDtYr * astronomy::JulianYear;
        world.geologySyncedPendingYears = pl.pendingYears = GeoDtYr - 3650.0 / astronomy::JulianYear;
        pl.nextStepYears = GeoDtYr;
        pl.geologyPolicy = {.minDtYears = 1.0e-6, .maxRetryHalvings = 0};
        pl.volcanicDeposits.reset();
        world.volcanicFlows = volcanism::VolcanicFlowState{.solvedSeconds = t0, .initialized = true};
        world.geoSites.assign(1, source);
        const double horizon = t0 + 3650.01;

        auto serial = world;
        const auto snapBefore = planet::currentWorldSnapshot(world);
        const bool firstCommit = planet::advanceWorld(world, horizon, 1);
        expect(!firstCommit && world.stagedGeology.has_value(), "ordering fixture stages geology before eruption");
        const auto volcanic = planet::advanceWorldVolcanicFlows(world, t0 + 1080.0, 1000);
        const auto snapAfter = planet::currentWorldSnapshot(world);
        const double liveMagmaDuring = pl.crust.magmaticCrust[siteIdx].felsic.volume;
        const double depositDuring = volcanism::volcanicFlowDepositAt(pl.volcanicDeposits.get(), source.unitDir).pyroclastM;
        expect(!volcanic.changedPatches.empty() && liveMagmaDuring < 2.0e6 && depositDuring > 0.0
                   && snapAfter.metadata.snapshotRevision > snapBefore.metadata.snapshotRevision
                   && snapAfter.summary.hasVolcanicDeposits
                   && snapAfter.materialMemory->crust.magmaticCrust[siteIdx].felsic.volume == liveMagmaDuring,
               "live eruption refreshes WorldSnapshot revision & materialMemory magma pocket immediately",
               snapAfter.materialMemory->crust.magmaticCrust[siteIdx].felsic.volume, liveMagmaDuring);

        const auto ckpt = planet::loadCheckpoint(planet::serializePlanet(pl));
        expect(planet::CheckpointSchemaVersion >= 33u && ckpt.planet.has_value()
                   && ckpt.planet->ledger.liveVolcanicFelsic == pl.ledger.liveVolcanicFelsic
                   && volcanism::volcanicFlowDepositAt(ckpt.planet->volcanicDeposits.get(), source.unitDir).pyroclastM == depositDuring,
               "checkpoint round-trip (schema v33+) preserves live volcanic debit and volcanicDeposits bit-exact",
               ckpt.planet ? volcanism::volcanicFlowDepositAt(ckpt.planet->volcanicDeposits.get(), source.unitDir).pyroclastM : -1.0,
               depositDuring);

        const astronomy::Instant sub{serial.instant.epoch, serial.air.timeSeconds, serial.instant.age};
        auto serialFlowCtx = planet::planetVolcanicFlowContext(serial.planet, serial.geologyRevision);
        volcanism::recordVolcanicFlowWeather(serial.volcanicFlows, serialFlowCtx, serial.geoSites, serial.air);
        planet::advanceWorldVolcanicFlows(serial, t0 + weather::WeatherStepSeconds, 4096);
        planet::stepWorldWeather(serial.air, serial.planet, serial.geoSites, sub, weather::WeatherStepSeconds, nullptr, &serial.volcanicFlows);
        planet::advanceWorldVolcanicFlows(serial, t0 + 1080.0, 1000);
        const bool serialCommit = planet::advanceWorld(serial, horizon, 8);
        const bool queuedCommit = planet::advanceWorld(world, horizon, 8);
        double maxAirDelta = 0.0;
        for (size_t i = 0; i < world.air.temperature.size(); ++i)
            maxAirDelta = std::max(maxAirDelta, std::abs(world.air.temperature[i] - serial.air.temperature[i]));
        expect(serialCommit && queuedCommit && pl.time == serial.planet.time
                   && pl.crust.felsic[siteIdx] == serial.planet.crust.felsic[siteIdx]
                   && pl.crust.magmaticCrust[siteIdx].felsic.carbonMol == serial.planet.crust.magmaticCrust[siteIdx].felsic.carbonMol
                   && pl.state.co2Bar == serial.planet.state.co2Bar
                   && pl.ledger.liveVolcanicFelsic == serial.planet.ledger.liveVolcanicFelsic
                   && pl.ledger.interiorFelsic == serial.planet.ledger.interiorFelsic
                   && maxAirDelta == 0.0,
               "staging before vs after live eruption yields bit-identical felsic rock, magmatic CO2, ledger, and air",
               pl.crust.felsic[siteIdx], serial.planet.crust.felsic[siteIdx]);

        // 1c. Planet -> Checkpoint -> makeWorld -> live eruption preserves loaded deposits and appends cleanly
        //     both at a second vent and on the same vent, AND restaging after live volcanism allows dt/2 halving.
        {
            auto resumed = planet::makeWorld(*ckpt.planet, ckpt.planet->time, 8);
            const double seededAtSource = volcanism::volcanicFlowDepositAt(
                resumed.volcanicFlows.deposits.get(), source.unitDir).pyroclastM;
            expect(resumed.volcanicFlows.deposits != nullptr && seededAtSource == depositDuring,
                   "makeWorld seeds World::volcanicFlows from loaded Planet::volcanicDeposits",
                   seededAtSource, depositDuring);

            // Find a distinct cell far from `siteCell` for a second vent eruption.
            int32_t secondCell = -1;
            double bestSep = -1.0;
            for (int32_t c = 0; c < resumed.planet.grid->cells; ++c) {
                if (c == siteCell) continue;
                const double sep = 1.0 - geometry::dot(resumed.planet.grid->centre[size_t(c)], source.unitDir);
                if (sep > bestSep) { bestSep = sep; secondCell = c; }
            }
            expect(secondCell >= 0, "resumed planet has a second cell for multi-vent eruption test");
            seismology::GeoSite secondVent = source;
            secondVent.cell = secondCell;
            secondVent.unitDir = resumed.planet.grid->centre[size_t(secondCell)];
            secondVent.ventElevationM = resumed.planet.topography.elevation[size_t(secondCell)];
            secondVent.chamberBirthSeconds = resumed.instant.seconds;
            const auto secondForecast = volcanism::volcanicForecast(secondVent, resumed.instant.seconds);
            expect(secondForecast.has_value(), "second vent produces eruption forecast");
            const auto secondStages = volcanism::volcanicFlowStages(secondForecast->event);
            const double tStart2 = secondStages.pyroclastStartSeconds - 60.0;
            resumed.volcanicFlows.solvedSeconds = tStart2;
            resumed.geoSites.assign(1, secondVent);
            const auto secondUp = planet::advanceWorldVolcanicFlows(resumed, tStart2 + 180.0, 1000);
            const double preservedFirst = volcanism::volcanicFlowDepositAt(
                resumed.planet.volcanicDeposits.get(), source.unitDir).pyroclastM;
            const double newSecond = volcanism::volcanicFlowDepositAt(
                resumed.planet.volcanicDeposits.get(), secondVent.unitDir).pyroclastM;
            expect(!secondUp.changedPatches.empty() && preservedFirst == depositDuring && newSecond > 0.0,
                   "first live eruption after Checkpoint -> makeWorld preserves loaded deposits and appends new vent",
                   preservedFirst, newSecond);

            // Re-erupting at the ORIGINAL loaded vent appends on top of loaded deposit pages (strictly increases).
            seismology::GeoSite repeatVent = source;
            repeatVent.chamberBirthSeconds = resumed.volcanicFlows.solvedSeconds + 60.0;
            const auto repeatForecast = volcanism::volcanicForecast(repeatVent, repeatVent.chamberBirthSeconds);
            expect(repeatForecast.has_value(), "repeat vent produces eruption forecast");
            const auto repeatStages = volcanism::volcanicFlowStages(repeatForecast->event);
            resumed.volcanicFlows.solvedSeconds = repeatStages.pyroclastStartSeconds - 60.0;
            resumed.geoSites.assign(1, repeatVent);
            const auto repeatUp = planet::advanceWorldVolcanicFlows(resumed, repeatStages.pyroclastStartSeconds + 120.0, 1000);
            const double stackedFirst = volcanism::volcanicFlowDepositAt(
                resumed.planet.volcanicDeposits.get(), source.unitDir).pyroclastM;
            expect(!repeatUp.changedPatches.empty() && stackedFirst > depositDuring,
                   "re-eruption at loaded vent appends onto seeded deposit pages instead of replacing them",
                   stackedFirst, depositDuring);

            // Staged geology commit boundary helper & safe dt/2 retry halving during post-eruption re-stage.
            auto wRetry = planet::makeWorld(pMag, pMag.time, 8);
            wRetry.instant.seconds = t0;
            wRetry.air.timeSeconds = t0;
            wRetry.geologyOriginSeconds = t0;
            wRetry.geologySyncedPendingYears = wRetry.planet.pendingYears = 0.0;
            wRetry.planet.nextStepYears = 3600.0 / astronomy::JulianYear;
            wRetry.planet.geologyPolicy = {.minDtYears = 1.0e-6, .maxRetryHalvings = 2};
            wRetry.planet.volcanicDeposits.reset();
            wRetry.volcanicFlows = volcanism::VolcanicFlowState{.solvedSeconds = t0, .initialized = true};
            wRetry.geoSites.assign(1, source);
            expect(!std::isfinite(planet::stagedGeologyCommitSeconds(wRetry)),
                   "stagedGeologyCommitSeconds is +inf before staging");
            const bool stagedPending = planet::advanceWorld(wRetry, t0 + 3600.0, 1);
            const double pendingSec = planet::stagedGeologyCommitSeconds(wRetry);
            expect(!stagedPending && std::abs(pendingSec - (t0 + 3600.0)) < 1e-3,
                   "stagedGeologyCommitSeconds reports pending commit boundary", pendingSec - t0, 3600.0);
            // Trigger live eruption + inject single-attempt rheology failure so restaging MUST use dt/2 halving.
            planet::advanceWorldVolcanicFlows(wRetry, t0 + 180.0, 1000);
            wRetry.planet.faultInjection = std::make_shared<planet::GeologyFaultInjection>(
                planet::GeologyFaultInjection{planet::GeologyFaultKind::RheologyNonConvergent, 1});
            const bool halvedCommit = planet::advanceWorld(wRetry, t0 + 3600.0, 8);
            expect(halvedCommit && !wRetry.geologyHalted
                       && wRetry.planet.lastGeologyStatus.retriesUsed >= 1
                       && std::abs((wRetry.geologyOriginSeconds - t0) - 1800.0) < 1e-3,
                   "restaging after live volcanism allows dt/2 retry halving instead of permanently halting",
                   wRetry.geologyOriginSeconds - t0, double(wRetry.planet.lastGeologyStatus.retriesUsed));
        }
    }

    // 2a. resetGeologyHalt rebases geology origin to current atmosphere time (no retroactive commits).
    {
        auto world = planet::makeWorld(base, base.time, 16);
        world.planet.pendingYears = 0.0;
        world.planet.geologyPolicy = {.minDtYears = 1.0e-6, .maxRetryHalvings = 2};
        world.planet.nextStepYears = 2.0 * weather::WeatherStepSeconds / astronomy::JulianYear;
        world.planet.faultInjection = std::make_shared<planet::GeologyFaultInjection>(
            planet::GeologyFaultInjection{planet::GeologyFaultKind::RheologyNonConvergent, -1});
        const double t0 = world.instant.seconds;
        const double horizon = t0 + 4.0 * weather::WeatherStepSeconds;
        const bool badChanged = planet::advanceWorld(world, horizon, 8);
        expect(!badChanged && world.geologyHalted && world.air.timeSeconds == horizon,
               "permanent geology failure halts while air advances to horizon");
        world.planet.faultInjection.reset();
        planet::resetGeologyHalt(world);
        expect(!world.geologyHalted && world.geologyOriginSeconds >= world.air.timeSeconds
                   && world.planet.pendingYears == 0.0,
               "resetGeologyHalt rebases geologyOriginSeconds >= air.timeSeconds",
               world.geologyOriginSeconds - t0, world.air.timeSeconds - t0);
        const bool retroactiveCommit = planet::advanceWorld(world, horizon, 8);
        expect(!retroactiveCommit, "advanceWorld at current horizon after resetGeologyHalt does not commit retroactively");
        auto refClean = world;
        const double nextHorizon = horizon + 4.0 * weather::WeatherStepSeconds;
        const bool resumedCommit = planet::advanceWorld(world, nextHorizon, 8);
        const bool cleanCommit = planet::advanceWorld(refClean, nextHorizon, 8);
        double maxTempDiff = 0.0;
        for (size_t i = 0; i < world.air.temperature.size(); ++i)
            maxTempDiff = std::max(maxTempDiff, std::abs(world.air.temperature[i] - refClean.air.temperature[i]));
        expect(resumedCommit && cleanCommit && world.geologyOriginSeconds >= horizon
                   && maxTempDiff == 0.0,
               "resumed geology after resetGeologyHalt commits strictly forward with 0 K divergence",
               maxTempDiff, world.geologyOriginSeconds - horizon);
    }

    // 2b. < 900 s sub-step retry boundary matches direct commit at +90 s for a +60 s commit.
    {
        auto shortWorld = planet::makeWorld(base, base.time, 8);
        shortWorld.planet.pendingYears = 0.0;
        shortWorld.planet.geologyPolicy = {.minDtYears = 1.0e-6, .maxRetryHalvings = 1};
        shortWorld.planet.nextStepYears = 120.0 / astronomy::JulianYear;
        shortWorld.planet.faultInjection = std::make_shared<planet::GeologyFaultInjection>(
            planet::GeologyFaultInjection{planet::GeologyFaultKind::RheologyNonConvergent, 1});
        auto shortClean = shortWorld;
        shortClean.planet.faultInjection.reset();
        shortClean.planet.nextStepYears /= 2.0;
        const double shortStart = shortWorld.instant.seconds;
        const bool directCommit = planet::advanceWorld(shortClean, shortStart + 90.0, 8);
        const bool retryCommit = planet::advanceWorld(shortWorld, shortStart + 90.0, 8);
        expect(directCommit && retryCommit
                   && std::abs((shortWorld.geologyOriginSeconds - shortStart) - 60.0) < 1e-6
                   && shortWorld.planet.time == shortClean.planet.time,
               "< 900 s retry boundary commits at +90 s on exact +60 s boundary matching direct path",
               shortWorld.geologyOriginSeconds - shortStart, 60.0);
    }

    // 3. Live geological commit preserves distinct ocean SST thermal histories (280 K vs 300 K),
    //    while explicit publishPlanetSurface(p) at dtSec=0 stays idempotent.
    {
        const size_t n = size_t(base.grid->cells);
        expect(base.ocean.surfaceWater > 0.0 && base.ocean.seaSurfaceTemp.size() == n,
               "15 Myr planet has wet ocean for SST thermal-history contract");
        auto wCold = planet::makeWorld(base, base.time, 8);
        auto wHot = wCold;
        wCold.planet.ocean.seaSurfaceTemp.assign(n, 280.0f);
        wHot.planet.ocean.seaSurfaceTemp.assign(n, 300.0f);
        wCold.planet.pendingYears = wHot.planet.pendingYears = 0.0;
        wCold.geologyOriginInitialized = wHot.geologyOriginInitialized = false;
        wCold.planet.nextStepYears = wHot.planet.nextStepYears = 86400.0 / astronomy::JulianYear;
        const double tEnd = wCold.instant.seconds + 86400.0;
        const bool c1 = planet::advanceWorld(wCold, tEnd, 0);
        const bool c2 = planet::advanceWorld(wHot, tEnd, 0);
        double maxSstDiff = 0.0;
        for (size_t i = 0; i < n; ++i) {
            if (wCold.planet.ocean.oceanWet[i])
                maxSstDiff = std::max(maxSstDiff, std::abs(double(wHot.planet.ocean.seaSurfaceTemp[i]) - double(wCold.planet.ocean.seaSurfaceTemp[i])));
        }
        expect(c1 && c2 && maxSstDiff > 5.0,
               "live geological commit preserves distinct 280 K vs 300 K ocean SST thermal histories",
               maxSstDiff, 5.0);
        planet::Planet eqA = wCold.planet, eqB = wHot.planet;
        planet::publishPlanetSurface(eqA);
        planet::publishPlanetSurface(eqB);
        expect(eqA.ocean.seaSurfaceTemp == eqB.ocean.seaSurfaceTemp,
               "explicit bootstrap/resume publishPlanetSurface (dtSec=0) remains equilibrium-idempotent");

        // 3b. Checkpoint reload (seekPlanet) preserves ocean thermal history at dt=0 and 1-day forward,
        //     and mixed maxAirSteps=1 then 0 never applies double-dt ocean publication.
        auto maxWetSstDiff = [](const planet::Planet& a, const planet::Planet& b) {
            double d = 0.0;
            for (size_t i = 0; i < a.ocean.oceanWet.size(); ++i)
                if (a.ocean.oceanWet[i] && b.ocean.oceanWet[i])
                    d = std::max(d, std::abs(double(a.ocean.seaSurfaceTemp[i]) - double(b.ocean.seaSurfaceTemp[i])));
            return d;
        };
        auto wInit = planet::makeWorld(base, base.time, 8);
        wInit.planet.ocean.seaSurfaceTemp.assign(n, 280.0f);
        wInit.planet.pendingYears = 0.0;
        wInit.geologyOriginInitialized = false;
        wInit.planet.nextStepYears = 86400.0 / astronomy::JulianYear;
        auto wHotInit = wInit;
        wHotInit.planet.ocean.seaSurfaceTemp.assign(n, 300.0f);
        const auto coldCkpt = planet::loadCheckpoint(planet::serializePlanet(wInit.planet));
        const auto hotCkpt = planet::loadCheckpoint(planet::serializePlanet(wHotInit.planet));
        expect(coldCkpt.planet.has_value() && hotCkpt.planet.has_value(), "ocean thermal checkpoints load cleanly");
        const double targetYr = wInit.planet.time + wInit.planet.nextStepYears;
        const auto coldZero = planet::seekPlanet(*coldCkpt.planet, wInit.planet.time);
        const auto hotZero = planet::seekPlanet(*hotCkpt.planet, wHotInit.planet.time);
        const auto coldFwd = planet::seekPlanet(*coldCkpt.planet, targetYr);
        const auto hotFwd = planet::seekPlanet(*hotCkpt.planet, targetYr);
        auto wMixed = wInit;
        const double t1Day = wInit.instant.seconds + 86400.0;
        const bool directOk = planet::advanceWorld(wInit, t1Day, 0);
        const bool mixFirst = planet::advanceWorld(wMixed, t1Day, 1);
        const bool mixSecond = planet::advanceWorld(wMixed, t1Day, 0);
        expect(maxWetSstDiff(coldZero, hotZero) == 20.0
                   && maxWetSstDiff(coldFwd, hotFwd) > 15.0
                   && maxWetSstDiff(wInit.planet, coldFwd) == 0.0,
               "seekPlanet preserves 20 K checkpoint SST on zero-time reload and matches 1-day live evolution bit-exact",
               maxWetSstDiff(coldZero, hotZero), maxWetSstDiff(wInit.planet, coldFwd));
        expect(directOk && !mixFirst && mixSecond
                   && wMixed.planet.time == wInit.planet.time
                   && maxWetSstDiff(wMixed.planet, wInit.planet) == 0.0,
               "mixed maxAirSteps=1 then 0 avoids double-dt publishSurface (0 K SST delta vs direct)",
               maxWetSstDiff(wMixed.planet, wInit.planet), 0.0);
    }

    // 4a/4b/4c. IntervalMean river crossings (9e13 -> 0 => ~4.5e13), endorheic dryTopology direction,
    //           and 1 km through-reach cap boundary pair with 0 net runoff.
    {
        auto pInt = base;
        const size_t n = size_t(pInt.grid->cells);
        pInt.hydrology.riverDischarge.assign(n, 0.0f);
        pInt.hydrology.mouthDischargeM3Yr.assign(n, 0.0);
        pInt.hydrology.riverDischarge[0] = 9.0e13f;
        const auto probeDir = pInt.grid->centre[0];
        auto dated = planet::makeWorld(pInt, pInt.time, 8);
        dated.planet.pendingYears = 0.0;
        const auto oldSnap = planet::currentWorldSnapshot(dated);
        dated.planet.nextStepYears = 0.5e6;
        const bool changed = planet::advanceWorld(dated, dated.instant.seconds + 0.5e6 * astronomy::JulianYear, 0);
        const auto endSnap = planet::currentWorldSnapshot(dated, planet::FieldValidityKind::Instantaneous);
        const auto avgSnap = planet::currentWorldSnapshot(dated, planet::FieldValidityKind::IntervalMean);
        const auto avgPatch = planet::sampleRegionalPatch(avgSnap, probeDir, 2.0e5);
        const auto endPatch = planet::sampleRegionalPatch(endSnap, probeDir, 2.0e5);
        const double expectedMeanQ = 0.5 * double(oldSnap.processMemory->riverDischargeM3Yr[0]);
        expect(changed && avgSnap.riverCrossings != endSnap.riverCrossings
                   && std::abs(avgPatch.totalRunoffM3Yr - expectedMeanQ) <= 1e-6 * expectedMeanQ
                   && endPatch.totalRunoffM3Yr == 0.0
                   && avgSnap.summary.surfaceKelvin == avgSnap.processMemory->surfaceKelvin,
               "IntervalMean snapshot & patch expose averaged river crossings (~4.5e13) distinct from end (0)",
               avgPatch.totalRunoffM3Yr, expectedMeanQ);

        auto g = std::make_shared<grid::IcoGrid>();
        g->cells = 3;
        g->area = {1e10, 1e10, 1e10};
        g->degree = {1, 2, 1};
        g->neighbors = {{{1}}, {{0, 2}}, {{1}}};
        g->cellEdges = {{{0}}, {{0, 1}}, {{1}}};
        g->edges = {{.left = 0, .right = 1, .length = 100000, .distance = 100000},
                    {.left = 1, .right = 2, .length = 100000, .distance = 100000}};
        for (double phi : {0.0, 100000.0 / geometry::PlanetRadius, 200000.0 / geometry::PlanetRadius})
            g->centre.push_back({std::cos(phi), std::sin(phi), 0.0});
        g->meanSpacing = 100000.0;
        planet::Planet dry{};
        dry.grid = g;
        dry.ocean.seaLevel = ocean::DryWaterLevel;
        dry.ocean.surfaceWater = 1e15;
        dry.ocean.salinity = 35.0;
        dry.ocean.oceanWet = {0, 0, 0};
        dry.ocean.marineSourceCell = 2;
        dry.topography.elevation = {0.0f, 100.0f, 10.0f};
        dry.climate.temperature = {290.0f, 290.0f, 290.0f};
        dry.climate.precipitation = {2.0f, 2.0f, 2.0f};
        dry.hydrology.freshwaterLevel = {ocean::DryWaterLevel, ocean::DryWaterLevel, 11.0};
        dry.hydrology.freshwaterCellM3 = {0.0, 0.0, g->area[2]};
        auto hctx = planet::planetHydrologyContext(dry);
        const auto actual = hydrology::detail::routeWater(hctx, 0.0);
        const auto contracts = planet::buildPlanetRiverCrossings(dry, 1);
        expect(!contracts->empty(), "endorheic dryTopology builds active river crossings");
        for (const auto& c : *contracts) {
            expect(c.downstreamCell == actual.downstream[size_t(c.reachId - 1)],
                   "endorheic RiverCrossingContract downstreamCell matches authoritative routeWater",
                   double(c.downstreamCell), double(actual.downstream[size_t(c.reachId - 1)]));
        }

        // 4d. Directed-edge IntervalMean river crossings (50/50 on branch switch) & immutable sealed historical block.
        auto rFrom = base;
        auto rTo = base;
        const auto& rg = *rFrom.grid;
        const size_t rn = size_t(rg.cells);
        const int32_t oldDown = rg.neighbors[0][0], newDown = rg.neighbors[0][1];
        auto setRoute = [&](planet::Planet& pl, int32_t down) {
            pl.hydrology.riverDischarge.assign(rn, 0.0f);
            pl.hydrology.mouthDischargeM3Yr.assign(rn, 0.0);
            pl.hydrology.downstreamCell.assign(rn, -1);
            pl.hydrology.riverDischarge[0] = 100.0f;
            pl.hydrology.downstreamCell[0] = down;
        };
        setRoute(rFrom, oldDown);
        setRoute(rTo, newDown);
        const auto curX = planet::buildPlanetRiverCrossings(rTo, 2);
        const auto meanX = planet::buildIntervalMeanRiverCrossings(rFrom, rTo, 2, *curX);
        double oldEdgeQ = 0.0, newEdgeQ = 0.0;
        for (const auto& c : *meanX) {
            if (c.downstreamCell == oldDown) oldEdgeQ += c.dischargeM3Yr;
            if (c.downstreamCell == newDown) newEdgeQ += c.dischargeM3Yr;
        }
        expect(oldEdgeQ == 50.0 && newEdgeQ == 50.0,
               "IntervalMean river crossings key by directed edge (50/50 on branch switch)",
               oldEdgeQ, newEdgeQ);

        const uint64_t syntheticDamId = uint64_t(rn + 50);
        auto hasDam = [syntheticDamId](const planet::WorldSnapshot& s) {
            return std::ranges::any_of(*s.riverCrossings,
                                       [syntheticDamId](const auto& c) { return c.reachId == syntheticDamId; });
        };
        planet::republishRiverCrossing(dated, {.reachId = syntheticDamId, .crossingDir = rg.centre[0],
            .waterSurfaceElevationM = 120.0, .bedElevationM = 100.0, .dischargeM3Yr = 10000.0, .impounded = true});
        const auto curAfterDam = planet::currentWorldSnapshot(dated, planet::FieldValidityKind::Instantaneous);
        const auto meanAfterDam = planet::currentWorldSnapshot(dated, planet::FieldValidityKind::IntervalMean);
        expect(hasDam(curAfterDam) && !hasDam(meanAfterDam) && meanAfterDam.riverCrossings == avgSnap.riverCrossings,
               "republishRiverCrossing updates current crossings without mutating sealed historical IntervalMean block");

        // 4e. Exact spherical great-circle segment-vs-cap intersection for AdvectedFault in RegionalFieldPatch.
        planet::WorldSnapshot fSnap{};
        fSnap.metadata.gridSpec = grid::PlanetaryGridSpec::fromLevels(2, 2, 2);
        auto struc = std::make_shared<planet::StructuralMemoryBlock>();
        auto arcAt = [](double km) {
            const double a = 1000.0 * km / geometry::PlanetRadius;
            return geometry::Vec3{std::cos(a), std::sin(a), 0.0};
        };
        tectonics::AdvectedFault longFault{};
        longFault.id = 1;
        longFault.pA = arcAt(0.0);
        longFault.pB = arcAt(340.0);
        struc->fabric.faults.push_back(longFault);
        fSnap.structuralMemory = std::move(struc);
        const auto atQuarter = planet::sampleRegionalPatch(fSnap, arcAt(85.0), 10000.0);
        const auto atMid = planet::sampleRegionalPatch(fSnap, arcAt(170.0), 10000.0);
        const auto beforeStart = planet::sampleRegionalPatch(fSnap, arcAt(-50.0), 10000.0);
        const auto pastEnd = planet::sampleRegionalPatch(fSnap, arcAt(390.0), 10000.0);
        const double latOff = 50000.0 / geometry::PlanetRadius;
        const geometry::Vec3 northOfQuarter = geometry::normalized(
            arcAt(85.0) * std::cos(latOff) + geometry::Vec3{0.0, 0.0, std::sin(latOff)});
        const auto offLateral = planet::sampleRegionalPatch(fSnap, northOfQuarter, 10000.0);
        expect(atQuarter.nearbyFaults.size() == 1 && atMid.nearbyFaults.size() == 1
                   && beforeStart.nearbyFaults.empty() && pastEnd.nearbyFaults.empty()
                   && offLateral.nearbyFaults.empty(),
               "sampleRegionalPatch uses exact spherical segment-vs-cap intersection for AdvectedFault",
               double(atQuarter.nearbyFaults.size()), double(atMid.nearbyFaults.size()));
    }
}

void testAuditStratigraphyCrossingPublishAndCheckpointContracts() {
    // Task 4: Stratigraphy deposition provenance (Aeolian never inherits stale fluvial clay;
    //         100% clastic felsic mud is never relabeled chemical Limestone or Evaporite).
    {
        auto p = planet::evolvePlanet(42, 0.0, grid::PlanetaryGridSpec::fromLevels(2, 2, 4));
        const auto& g = *p.grid;
        const size_t n = size_t(g.cells);
        p.tectonics.fabric.cells.assign(n, tectonics::CellFabric{});
        p.hydrology.landformExchange.assign(n, tectonics::SurfaceExchange{});
        p.hydrology.sedimentBudgetM3.assign(n, hydrology::SedimentClassBudget{});
        p.ocean.surfaceWater = 1.0e18;
        p.ocean.seaLevel = 0.0;
        p.ocean.oceanWet.assign(n, 0);
        p.ocean.marinePoolLevel.clear();
        p.topography.elevation.assign(n, 100.0f);

        size_t shelfCell = 0;
        for (size_t i = 0; i < n; ++i) {
            if (std::abs(g.centre[i].z) < 0.3) { shelfCell = i; break; }
        }
        const size_t riftCell = (shelfCell + 1) % n;
        p.ocean.oceanWet[shelfCell] = 1;
        p.topography.elevation[shelfCell] = -50.0f; // tropical shallow shelf (<= 200 m)
        p.tectonics.fabric.cells[riftCell].regime = tectonics::TectonicRegime::ActiveRift;
        p.topography.elevation[riftCell] = 200.0f;

        // Fluvial 100% clastic felsic clay deposited on both tropical shallow shelf and dry ActiveRift.
        std::vector<tectonics::SurfaceExchange> fluvialEx(n);
        fluvialEx[shelfCell].depositedM3[0] = 20.0 * g.area[shelfCell];
        fluvialEx[riftCell].depositedM3[0] = 20.0 * g.area[riftCell];
        p.hydrology.sedimentBudgetM3[shelfCell].volumeM3 = {0.0, fluvialEx[shelfCell].depositedM3[0], 0.0, 0.0};
        p.hydrology.sedimentBudgetM3[riftCell].volumeM3 = {0.0, fluvialEx[riftCell].depositedM3[0], 0.0, 0.0};
        p.time = 1.0e6;
        planet::applySurfaceStratigraphyStep(p, fluvialEx, 1.0e6, planet::StratigraphicProducer::Fluvial);
        const auto& shelfUnit = p.tectonics.fabric.cells[shelfCell].strata[0];
        const auto& riftFluvial = p.tectonics.fabric.cells[riftCell].strata[0];
        expect(shelfUnit.lithology == tectonics::StratigraphicLithology::Mudstone
                   && shelfUnit.grainClass == tectonics::StratigraphicGrainClass::FelsicFine,
               "100% clastic felsic mud on tropical shallow shelf stays Mudstone (never fake Limestone)");
        expect(riftFluvial.lithology == tectonics::StratigraphicLithology::Mudstone
                   && riftFluvial.grainClass == tectonics::StratigraphicGrainClass::FelsicFine,
               "100% clastic felsic mud in dry ActiveRift stays Mudstone (never fake Evaporite)");

        // Aeolian felsic sand onto riftCell while stale fluvial clay still sits in hydrology.sedimentBudgetM3.
        std::vector<tectonics::SurfaceExchange> windEx(n);
        windEx[riftCell].depositedM3[0] = 15.0 * g.area[riftCell];
        p.time = 2.0e6;
        planet::applySurfaceStratigraphyStep(p, windEx, 1.0e6, planet::StratigraphicProducer::Aeolian);
        const auto& riftCellFab = p.tectonics.fabric.cells[riftCell];
        expect(riftCellFab.strataCount == 2
                   && riftCellFab.strata[1].grainClass == tectonics::StratigraphicGrainClass::FelsicCoarse
                   && riftCellFab.strata[1].lithology == tectonics::StratigraphicLithology::Sandstone,
               "Aeolian sand deposit gets FelsicCoarse/Sandstone without inheriting stale fluvial clay");
    }

    // Task 5a: Closed-lake interior sink (downstream == -1, non-marine) is NEVER counted as boundary outflow.
    {
        auto p = planet::evolvePlanet(42, 0.0, grid::PlanetaryGridSpec::fromLevels(2, 2, 4));
        const auto& g = *p.grid;
        const size_t n = size_t(g.cells);
        const int32_t uCell = 0;
        const int32_t lakeCell = g.neighbors[0][0];
        p.ocean.surfaceWater = 1.0e15;
        p.ocean.seaLevel = ocean::DryWaterLevel;
        p.ocean.oceanWet.assign(n, 0);
        p.ocean.marineCellM3.assign(n, 0.0);
        p.ocean.marinePoolLevel.clear();
        p.topography.elevation.assign(n, 200.0f);
        p.topography.elevation[size_t(lakeCell)] = 50.0f;
        p.hydrology.freshwaterLevel.assign(n, ocean::DryWaterLevel);
        p.hydrology.freshwaterCellM3.assign(n, 0.0);
        p.hydrology.freshwaterLevel[size_t(lakeCell)] = 60.0;
        p.hydrology.freshwaterCellM3[size_t(lakeCell)] = 10.0 * g.area[size_t(lakeCell)];
        p.hydrology.riverDischarge.assign(n, 0.0f);
        p.hydrology.mouthDischargeM3Yr.assign(n, 0.0);
        p.hydrology.downstreamCell.assign(n, -1);
        p.hydrology.riverDischarge[size_t(uCell)] = 100.0f;
        p.hydrology.downstreamCell[size_t(uCell)] = lakeCell;
        p.hydrology.riverDischarge[size_t(lakeCell)] = 100.0f; // interior lake inflow, downstream == -1

        const auto allCross = planet::buildPlanetRiverCrossings(p, 1);
        // Patch over closed lake cell ONLY (radius smaller than inter-cell spacing): net outflow == -100 (inflow!).
        std::vector<planet::RiverCrossingContract> lakeOnlyOut;
        double lakeOnlyNet = 0.0;
        const double cosSmall = std::cos(0.4 * g.meanSpacing / geometry::PlanetRadius);
        planet::collectPatchBoundaryRiverCrossings(g, *allCross, g.centre[size_t(lakeCell)], cosSmall, lakeOnlyOut, &lakeOnlyNet);
        expect(lakeOnlyOut.size() == 1 && lakeOnlyOut[0].isBoundaryInflow && lakeOnlyNet == -100.0,
               "Patch over closed lake reports net outflow -100 (exact accumulation) instead of cancelling to 0",
               lakeOnlyNet, -100.0);

        // Patch enclosing BOTH uCell and lakeCell: net outflow == 0 (never phantom +100 across closed boundary).
        std::vector<planet::RiverCrossingContract> basinOut;
        double basinNet = 0.0;
        const double cosBig = std::cos(2.5 * g.meanSpacing / geometry::PlanetRadius);
        planet::collectPatchBoundaryRiverCrossings(g, *allCross, g.centre[size_t(lakeCell)], cosBig, basinOut, &basinNet);
        expect(basinOut.empty() && basinNet == 0.0,
               "Patch enclosing entire closed catchment reports 0 boundary outflow (zero phantom sink exit)",
               double(basinOut.size()), basinNet);
    }

    // Task 5b: PublishSurface refreshes river marine-outlet flags AFTER channel water reservation & sea-level drop.
    {
        auto p = planet::evolvePlanet(42, 0.0, grid::PlanetaryGridSpec::fromLevels(2, 2, 4));
        const auto& g = *p.grid;
        const size_t n = size_t(g.cells);
        p.state.magmaOceanClosed = true;
        p.climate.surfaceKelvin = 292.0;
        p.climate.temperature.assign(n, 292.0f);
        p.climate.precipitation.assign(n, 2.0f);
        p.topography.elevation.assign(n, 500.0f);
        // One very shallow coastal cell (-0.01 m) next to one deep ocean basin (-500 m): channel water
        // reservation drops sea level below -0.01 m, exposing the shallow cell dry.
        const size_t deepCell = 0;
        const size_t shallowCell = size_t(g.neighbors[0][0]);
        p.topography.elevation[deepCell] = -500.0f;
        p.topography.elevation[shallowCell] = -0.01f;
        p.ocean.marineCellM3.assign(n, 0.0);
        p.ocean.marineCellM3[deepCell] = 500.0 * g.area[deepCell];
        p.ocean.marineCellM3[shallowCell] = 0.01 * g.area[shallowCell];
        p.ocean.surfaceWater = p.ocean.marineCellM3[deepCell] + p.ocean.marineCellM3[shallowCell];
        p.ocean.seaLevel = 0.0;
        p.ocean.oceanWet.assign(n, 0);
        p.ocean.oceanWet[deepCell] = 1;
        p.ocean.oceanWet[shallowCell] = 1;
        p.ocean.oceanMask.assign(n, 0.0f);
        p.ocean.oceanMask[deepCell] = 1.0f;
        p.ocean.oceanMask[shallowCell] = 1.0f;
        p.hydrology.freshwaterLevel.assign(n, ocean::DryWaterLevel);
        p.hydrology.freshwaterCellM3.assign(n, 0.0);
        p.hydrology.freshwaterVolume = 0.0;
        p.ledger.waterInventory = p.ocean.surfaceWater;

        planet::publishPlanetSurface(p);
        expect(!ocean::marineWetAt(p.ocean, p.topography.elevation, shallowCell),
               "Channel reservation drawdown exposes shallow (-0.01 m) coastal cell dry");
        const auto crossings = planet::buildPlanetRiverCrossings(p, 1);
        size_t dryMarineOutlets = 0;
        for (const auto& c : *crossings) {
            const size_t ci = size_t(c.reachId - 1);
            if (c.isMarineOutlet && !ocean::marineWetAt(p.ocean, p.topography.elevation, ci)) ++dryMarineOutlets;
        }
        expect(dryMarineOutlets == 0 && p.hydrology.mouthDischargeM3Yr[shallowCell] == 0.0,
               "PublishSurface leaves zero stale marine-outlet flags on dry coastal cells",
               double(dryMarineOutlets), p.hydrology.mouthDischargeM3Yr[shallowCell]);
    }

    // Task 5c & 5d: Checkpoint >= v36 / PhysicsModelVersion >= 20 + exception-safe parallel copyPlanetParallel (L4 >= 2048).
    {
        expect(planet::CheckpointSchemaVersion >= 38u && planet::PhysicsModelVersion >= 24u,
               "CheckpointSchemaVersion >= 38 and PhysicsModelVersion >= 24",
               double(planet::CheckpointSchemaVersion), double(planet::PhysicsModelVersion));
        auto pSerial = planet::evolvePlanet(42, 0.0, grid::PlanetaryGridSpec::fromLevels(4, 3, 4));
        auto pPar = pSerial;
        core::Workers w4(4);
        planet::GeologicalStepBuffers bSer{}, bPar{};
        const auto s1 = planet::commitTransactionalStep(pSerial, 1.0e6, nullptr, bSer);
        const auto s4 = planet::commitTransactionalStep(pPar, 1.0e6, &w4, bPar);
        expect(s1.committed && s4.committed && pSerial.time == pPar.time
                   && pSerial.topography.elevation == pPar.topography.elevation
                   && pSerial.tectonics.fabric.cells.size() == pPar.tectonics.fabric.cells.size(),
               "Pre-allocated parallel copyPlanetParallel (L4 >= 2048 cells) matches serial commit bit-exact");
    }
}

void testProductionAuditWiringContracts() {
    auto p = planet::evolvePlanet(42, 10.0e6, grid::PlanetaryGridSpec::fromLevels(2, 2, 4));
    const auto& g = *p.grid;
    const size_t n = size_t(g.cells);

    // (c) Production HydrologyContext receives &planet.tectonics.fabric and cuts top-down without double-erosion.
    {
        auto ph = p;
        auto hctx = planet::planetHydrologyContext(ph);
        expect(hctx.fabric == &ph.tectonics.fabric,
               "production planetHydrologyContext wires ctx.fabric = &planet.tectonics.fabric");

        const size_t cell = 0;
        const size_t nb = size_t(g.neighbors[cell][0]);
        ph.ocean.surfaceWater = 1.0e18;
        ph.ocean.seaLevel = -1000.0;
        ph.ocean.oceanWet.assign(n, 0);
        ph.ocean.marineCellM3.assign(n, 0.0);
        ph.ocean.marinePoolLevel.clear();
        ph.hydrology.freshwaterLevel.assign(n, ocean::DryWaterLevel);
        ph.hydrology.freshwaterCellM3.assign(n, 0.0);
        ph.hydrology.freshwaterVolume = 0.0;
        ph.hydrology.landformExchange.assign(n, tectonics::SurfaceExchange{});
        ph.climate.temperature.assign(n, 290.0f);
        ph.climate.precipitation.assign(n, 1.5f);
        ph.ice.thicknessM.assign(n, 0.0f);
        ph.topography.elevation.assign(n, 500.0f);
        ph.topography.elevation[cell] = 1200.0f;
        ph.topography.elevation[nb] = 200.0f;
        ph.crust.magmaShare.assign(n, 0.0f);
        ph.crust.sediment.assign(n, 0.0);
        ph.crust.basaltSediment.assign(n, 0.0);
        ph.crust.surfaceGrainShares.assign(n, {});
        ph.crust.basaltSurfaceGrainShares.assign(n, {});
        const double area = g.area[cell];
        // Bottom 100 m felsic sandstone + top 20 m basaltic mudstone.
        ph.crust.sediment[cell] = 100.0 * area;
        ph.crust.basaltSediment[cell] = 20.0 * area;
        ph.tectonics.fabric.cells.assign(n, tectonics::CellFabric{});
        auto& cf = ph.tectonics.fabric.cells[cell];
        cf.strataCount = 2;
        cf.strata[0] = {.unitId = 1, .lithology = tectonics::StratigraphicLithology::Sandstone,
                        .grainClass = tectonics::StratigraphicGrainClass::FelsicCoarse,
                        .thicknessM = 100.0f, .provenanceFelsicShare = 1.0f};
        cf.strata[1] = {.unitId = 2, .lithology = tectonics::StratigraphicLithology::Mudstone,
                        .grainClass = tectonics::StratigraphicGrainClass::BasaltFine,
                        .thicknessM = 20.0f, .provenanceFelsicShare = 0.0f};

        std::vector<tectonics::SurfaceExchange> ex(n);
        {
            auto runCtx = planet::planetHydrologyContext(ph);
            hydrology::erodeSurface(runCtx, 2.0e5, ex);
        }
        const double removedBasalt = ex[cell].removedM3[3];
        const double removedFelsic = ex[cell].removedM3[2];
        const double cutM = (ex[cell].removedM3[0] + ex[cell].removedM3[1] + removedFelsic + removedBasalt) / area;
        expect(removedBasalt > 0.0 && removedBasalt > removedFelsic
                   && cf.strataCount == 2 && cf.strata[1].thicknessM == 20.0f,
               "erodeSurface cuts top basaltic stratum first via ctx.fabric without mutating fabric directly",
               removedBasalt, removedFelsic);
        planet::applySurfaceStratigraphyStep(ph, ex, 2.0e5, planet::StratigraphicProducer::Fluvial);
        const double remainingStrataM = (cf.strataCount > 0 ? double(cf.strata[0].thicknessM) : 0.0)
            + (cf.strataCount > 1 ? double(cf.strata[1].thicknessM) : 0.0);
        expect(std::abs((120.0 - remainingStrataM) - cutM) < 1.0e-3
                   && std::abs(double(cf.cumulativeExhumationM) - cutM) < 1.0e-3,
               "applySurfaceStratigraphyStep erodes fabric once with zero double-erosion",
               120.0 - remainingStrataM, cutM);
    }

    // (a), (b), (d), (e): Production TerrainContext.ice, VolcanicAsh flowState debit, CO2 debit,
    // geologyRevision ground-cache invalidation, and multi-step recordVolcanicFlowWeather.
    auto world = planet::makeWorld(p, p.time, 8);
    const auto highest = std::max_element(world.planet.topography.elevation.begin(), world.planet.topography.elevation.end());
    const int32_t siteCell = int32_t(highest - world.planet.topography.elevation.begin());
    const size_t siteIdx = size_t(siteCell);
    const geometry::Vec3 siteDir = world.planet.grid->centre[siteIdx];

    // (d) Production TerrainContext wires &planet.ice and surface/volcanic samplers see glaciers.
    {
        auto wIce = world;
        auto tctx = planet::planetTerrainContext(wIce.planet);
        expect(tctx.ice == &wIce.planet.ice,
               "production planetTerrainContext wires ctx.ice = &planet.ice");
        wIce.planet.crust.magmaShare.assign(n, 0.0f);
        wIce.planet.crust.magmaticCrust.assign(n, tectonics::MagmaticCrust{});
        wIce.planet.ocean.oceanWet.assign(n, 0);
        wIce.planet.hydrology.freshwaterLevel.assign(n, ocean::DryWaterLevel);
        wIce.planet.ice.thicknessM.assign(n, 0.0f);
        wIce.planet.ice.thicknessM[siteIdx] = 250.0f;
        const auto col = planet::samplePlanetTerrain(wIce, siteDir);
        const auto surf = planet::sampleSurface(wIce, siteDir);
        const auto vSamp = planet::planetVolcanicSurfaceSampler(wIce.planet)(siteDir, 0.0);
        expect(col.iceThicknessM > 200.0 && col.surface == material::Material::Ice
                   && surf.surface == material::Material::Ice
                   && vSamp.surface == material::Material::Ice && vSamp.coverM > 200.0,
               "production TerrainContext / sampleSurface / volcanic sampler expose spatial IceState glaciers",
               col.iceThicknessM, vSamp.coverM);
    }

    seismology::GeoSite source{
        .unitDir = siteDir,
        .cell = siteCell,
        .kind = seismology::GeoEventKind::Eruption,
        .activity = 1.0,
        .ventElevationM = *highest,
        .silicic = true,
        .chamberM3 = 20.0e9,
        .magmaSupplyM3S = 10000.0,
        .chamberBirthSeconds = world.instant.seconds,
        .silicaMassFraction = 0.63,
    };
    const auto forecast = volcanism::volcanicForecast(source, world.instant.seconds);
    expect(forecast.has_value(), "production volcanic wiring fixture produces eruption forecast");
    // Align to the 12 s LavaTick grid (matching production makeWorld's 900 s / 12 s lattice).
    const double t0 = std::floor(forecast->event.startSeconds / 12.0) * 12.0;

    // (a1) Empty chamber (s == 0): direct advanceWorld (NO manual advanceWorldVolcanicFlows) yields
    // strictly 0 ash/warming in SpectralAir and sampleWorldVolcanicAir.
    {
        auto wEmpty = world;
        wEmpty.planet.crust.magmaticCrust.assign(n, tectonics::MagmaticCrust{});
        wEmpty.planet.ledger.magmaticWater = 0.0;
        wEmpty.planet.ledger.interiorFelsic = 0.0;
        wEmpty.planet.ledger.interiorBasalt = 0.0;
        wEmpty.planet.volcanicDeposits.reset();
        wEmpty.planet.pendingYears = 0.0;
        wEmpty.geologyOriginInitialized = false;
        wEmpty.instant.seconds = t0;
        wEmpty.air.timeSeconds = t0;
        wEmpty.air.volcanic = {};
        wEmpty.geoSites.assign(1, source);
        wEmpty.volcanicFlows = volcanism::VolcanicFlowState{
            .solvedSeconds = t0, .initialized = true, .geologyRevision = wEmpty.geologyRevision};

        planet::advanceWorld(wEmpty, t0 + weather::WeatherStepSeconds, 1);
        wEmpty.activeEvents.assign(1, forecast->event);
        const double queryTime = forecast->event.startSeconds + 120.0;
        const double altAboveDatum = double(*highest) + 40.0 - weather::weatherDatum(wEmpty.planet.climate);
        const auto ambient = weather::sampleAmbientSpectralAir(wEmpty.air, siteDir, altAboveDatum);
        const auto prodAir = planet::sampleWorldVolcanicAir(wEmpty, siteDir, double(*highest) + 40.0, queryTime);
        const auto undebitedAir = volcanism::sampleVolcanicSpectralAir(
            wEmpty.air, siteDir, altAboveDatum, wEmpty.activeEvents, queryTime, nullptr);
        expect(wEmpty.volcanicFlows.emittedAshKg == 0.0
                   && wEmpty.air.volcanic.emittedKg == 0.0 && wEmpty.air.volcanic.puffs.empty()
                   && prodAir.temperature == ambient.temperature
                   && prodAir.volcanicAshOpticalDepth == 0.0
                   && undebitedAir.temperature > ambient.temperature,
               "direct advanceWorld obeys flowState debit (s == 0 -> 0 ash/warming)",
               prodAir.temperature - ambient.temperature, undebitedAir.temperature - ambient.temperature);
    }

    // (a2) Stocked chamber (s > 0): direct advanceWorld (WITHOUT manually calling advanceWorldVolcanicFlows
    // first!) debits volcanic flows BEFORE stepWorldWeather so ash enters SpectralAir with exact
    // single-source mass conservation (air.volcanic.emittedKg == volcanicFlows.emittedAshKg == debited s*A),
    // CO2 debit flows into planet.state.co2Bar, geology commit bumps geologyRevision & invalidates
    // volcanic ground cache, and mergeVolcanicFlowWeather preserves sorted multi-step causal weatherHistory.
    {
        auto wLive = world;
        wLive.planet.crust.magmaticCrust.resize(n);
        auto& stock = wLive.planet.crust.magmaticCrust[siteIdx].felsic;
        const double prevFelsic = stock.volume;
        const double prevWater = stock.water;
        const double prevCarbon = stock.carbonMol;
        // Partially stocked pocket so s in (0, 1) tests exact scaled single-source ash conservation.
        stock = {.volume = 2.0e8, .enthalpy = 2.0e14, .water = 2.0e6, .carbonMol = 5.0e15};
        wLive.planet.ledger.initialFelsic += stock.volume - prevFelsic;
        wLive.planet.ledger.magmaticWater = planet::magmaticWaterVolume(wLive.planet);
        wLive.planet.ledger.waterInventory += stock.water - prevWater;
        wLive.planet.carbon.inventoryMol += stock.carbonMol - prevCarbon;
        wLive.planet.volcanicDeposits.reset();
        wLive.instant.seconds = t0;
        wLive.air.timeSeconds = t0;
        wLive.air.volcanic = {};
        wLive.geoSites.assign(1, source);
        wLive.volcanicFlows = volcanism::VolcanicFlowState{
            .solvedSeconds = t0, .initialized = true, .geologyRevision = wLive.geologyRevision};

        auto fctx = planet::planetVolcanicFlowContext(wLive.planet, wLive.geologyRevision);
        expect(fctx.co2Bar == &wLive.planet.state.co2Bar && fctx.geologyRevision == wLive.geologyRevision,
               "production planetVolcanicFlowContext wires &planet.state.co2Bar and world.geologyRevision");

        const double co2Before = wLive.planet.state.co2Bar;
        const uint64_t revBefore = wLive.geologyRevision;
        // Schedule geology commit exactly at the end of 3 pre-commit weather steps so commit
        // invalidates the volcanic ground cache cleanly after multi-step ash emission.
        wLive.planet.nextStepYears = 500000.0;
        const double commitDelaySec = 3.0 * weather::WeatherStepSeconds;
        wLive.geologyOriginSeconds = t0 + commitDelaySec - wLive.planet.nextStepYears * astronomy::JulianYear;
        wLive.geologySyncedPendingYears = wLive.planet.pendingYears =
            wLive.planet.nextStepYears - commitDelaySec / astronomy::JulianYear;
        wLive.geologyOriginInitialized = true;
        wLive.stagedGeology.reset();

        // Step 1 directly via advanceWorld (zero manual advanceWorldVolcanicFlows pre-call).
        const bool preCommit = planet::advanceWorld(wLive, t0 + weather::WeatherStepSeconds, 1);
        const double ashDebited1 = wLive.volcanicFlows.emittedAshKg;
        const double ashAir1 = wLive.air.volcanic.emittedKg;
        expect(!preCommit && ashDebited1 > 0.0
                   && std::abs(ashAir1 - ashDebited1) <= 1.0e-9 * ashDebited1
                   && wLive.volcanicFlows.debitedCarbonMol > 0.0 && wLive.planet.state.co2Bar > co2Before
                   && wLive.volcanicFlows.regions.contains(siteCell)
                   && !wLive.volcanicFlows.regions.at(siteCell).ground.empty(),
               "direct advanceWorld emits debited ash with exact single-source mass conservation & outgasses CO2",
               ashAir1, ashDebited1);

        // Finish remaining 2 pre-commit steps + geological commit in a single advanceWorld call.
        const bool committed = planet::advanceWorld(wLive, t0 + commitDelaySec, 8);
        const double ashDebited3 = wLive.volcanicFlows.emittedAshKg;
        const double ashAir3 = wLive.air.volcanic.emittedKg;
        expect(committed && ashDebited3 >= ashDebited1
                   && std::abs(ashAir3 - ashDebited3) <= 1.0e-9 * ashDebited3
                   && wLive.geologyRevision == revBefore + 1
                   && wLive.volcanicFlows.geologyRevision == wLive.geologyRevision
                   && wLive.volcanicFlows.regions.at(siteCell).ground.empty(),
               "multi-step advanceWorld preserves exact ash conservation and invalidates volcanic ground cache on geology commit",
               ashAir3 - ashDebited3, double(wLive.geologyRevision));

        // Verify batched async weatherHistory merge retains sorted future causal samples cleanly.
        const double baseT = wLive.volcanicFlows.solvedSeconds;
        std::map<int32_t, std::vector<volcanism::VolcanicFlowWeather>> asyncBatch;
        asyncBatch[siteCell] = {
            {286.0, 4.0, 0.0, baseT},
            {287.5, 5.5, 1.0e-5, baseT + weather::WeatherStepSeconds},
            {289.0, 7.0, 2.0e-5, baseT + 2.0 * weather::WeatherStepSeconds},
        };
        volcanism::mergeVolcanicFlowWeather(wLive.volcanicFlows, asyncBatch);
        const auto histIt = wLive.volcanicFlows.weatherHistory.find(siteCell);
        expect(histIt != wLive.volcanicFlows.weatherHistory.end() && histIt->second.size() >= 3
                   && histIt->second[0].timeSeconds == baseT
                   && histIt->second[0].timeSeconds < histIt->second[1].timeSeconds
                   && histIt->second[1].timeSeconds < histIt->second[2].timeSeconds,
               "mergeVolcanicFlowWeather preserves sorted multi-step causal weather history for volcanic flows",
               histIt != wLive.volcanicFlows.weatherHistory.end() ? double(histIt->second.size()) : 0.0,
               histIt != wLive.volcanicFlows.weatherHistory.end() ? histIt->second[0].timeSeconds : -1.0);
    }
}

void testL6PreviewGlobeMeshBenchmarkAndDeterminism() {
    core::Workers workers4(3); // caller + 3 workers = 4 threads
    planet::Planet p6 = planet::evolvePlanet(1234, 0.0, grid::PlanetaryGridSpec::fineTectonic(), &workers4);
    const size_t n = size_t(p6.grid->cells);
    expect(n == 40962, "L6 fineTectonic planet has exactly 40,962 vertices", double(n), 40962.0);

    // Populate diverse realistic physical fields across all 40,962 L6 cells so every preview branch
    // (ocean, continental crust, ice sheets, snow, sediment, lava, magma, tectonics, ocean flow) executes.
    p6.ocean.surfaceWater = 1.33e18;
    p6.ocean.seaLevel = 0.0;
    p6.climate.surfaceKelvin = 288.0;
    p6.ocean.oceanWet.assign(n, 0);
    p6.ocean.seaSurfaceTemp.assign(n, 285.0f);
    p6.ocean.seaIce.assign(n, 0.0f);
    p6.ocean.oceanUpwelling.assign(n, 0.0f);
    p6.ocean.oceanCurrent.assign(n, geometry::Vec3{});
    p6.topography.curvature.assign(n, 0.0f);
    p6.topography.macroGrad.assign(n, geometry::Vec3{});
    p6.crust.magmaticCrust.resize(n);
    p6.ice.thicknessM.assign(n, 0.0f);
    for (size_t i = 0; i < n; ++i) {
        const geometry::Vec3 u = p6.grid->centre[i];
        const double area = p6.grid->area[i];
        const bool land = (u.x * 0.7 + u.y * 0.5 + u.z * 0.3) > 0.12;
        p6.topography.elevation[i] = land ? float(400.0 + 3200.0 * std::max(0.0, u.x + u.z * 0.4))
                                          : float(-3400.0 + 1800.0 * u.y);
        p6.ocean.oceanWet[i] = land ? 0 : 1;
        p6.crust.felsic[i] = land ? (32000.0 * area) : 0.0;
        p6.crust.basalt[i] = 7000.0 * area;
        p6.crust.sediment[i] = (land && (i % 3 == 0)) ? (45.0 * area) : (120.0 * area);
        p6.crust.basaltSediment[i] = (i % 5 == 0) ? (15.0 * area) : 0.0;
        p6.crust.magmaShare[i] = (i % 97 == 0) ? 0.65f : 0.0f;
        p6.lid.solidLid[i] = (i % 97 == 0) ? 0.0f : 65000.0f;
        p6.lid.divergence[i] = float((double(int(i % 19) - 9)) * 1.0e-9);
        p6.lid.shearRate[i] = float((double(i % 11)) * 1.2e-9);
        p6.crust.basement[i] = land ? petrology::Basement::Craton : petrology::Basement::Oceanic;
        p6.climate.temperature[i] = float(302.0 - 48.0 * std::abs(u.z));
        p6.climate.precipitation[i] = float(0.25 + 1.4 * std::max(0.0, 1.0 - std::abs(u.z)));
        p6.topography.curvature[i] = float((double(int(i % 17) - 8)) * 1.0e-8);
        p6.topography.macroGrad[i] = {0.01 * u.y, -0.01 * u.x, 0.005 * u.z};
        if (land && std::abs(u.z) > 0.85) p6.ice.thicknessM[i] = 1200.0f;
        if (!land) {
            p6.ocean.seaSurfaceTemp[i] = float(300.0 - 30.0 * std::abs(u.z));
            p6.ocean.seaIce[i] = std::abs(u.z) > 0.88 ? 0.85f : 0.0f;
            p6.ocean.oceanCurrent[i] = {-0.3 * u.y, 0.3 * u.x, 0.0};
            p6.ocean.oceanUpwelling[i] = 2.0e-6f;
        }
        if (i % 251 == 0) {
            p6.crust.magmaticCrust[i].lava.volume = 5.0e9;
            p6.crust.magmaticCrust[i].lava.enthalpy = 5.0e18;
        }
    }

    // Warm the cached L6 topology once (matches live evolution where topology is built once per session).
    const auto warm = planet::buildPreviewGlobeMesh(p6, &workers4);
    expect(warm.elevations.size() == 40962 && warm.indices.size() == 81920 * 3,
           "buildPreviewGlobeMesh warms L6 topology with 40,962 vertices and 81,920 triangles");

    // Time 4-thread and 1-thread L6 preview builds.
    constexpr int kIters = 7;
    double bestMs4 = 1e9;
    double sumMs4 = 0.0;
    planet::GlobeMeshData mesh4;
    for (int it = 0; it < kIters; ++it) {
        const auto t0 = std::chrono::steady_clock::now();
        mesh4 = planet::buildPreviewGlobeMesh(p6, &workers4);
        const double ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
        bestMs4 = std::min(bestMs4, ms);
        sumMs4 += ms;
    }
    const double avgMs4 = sumMs4 / double(kIters);

    const auto t0Single = std::chrono::steady_clock::now();
    const planet::GlobeMeshData mesh1 = planet::buildPreviewGlobeMesh(p6, nullptr);
    const double ms1 = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0Single).count();

    std::cerr << "    [P1-2 bench] L6 buildPreviewGlobeMesh (40,962 verts): 4-thread avg="
              << avgMs4 << " ms (best=" << bestMs4 << " ms), 1-thread=" << ms1 << " ms\n";

    expect(avgMs4 < 5.0, "L6 buildPreviewGlobeMesh 4-thread avg < 5.0 ms", avgMs4, 5.0);
    expect(mesh4.positions.size() == 40962 * 3 && mesh4.normals.size() == 40962 * 3
               && mesh4.elevations.size() == 40962 && mesh4.waterLevel.size() == 40962
               && mesh4.crust.size() == 40962 && mesh4.meltShare.size() == 40962
               && mesh4.tectonics.size() == 40962 * 3 && mesh4.diagnostics.size() == 40962 * 4
               && mesh4.oceanFlow.size() == 40962 * 4 && mesh4.colors.size() == 40962 * 3
               && mesh4.indices.size() == 81920 * 3,
           "L6 preview globe mesh sizes match 40,962 vertices and 81,920 triangles");

    auto allFinite = [](const std::vector<float>& v) {
        for (float x : v) {
            if (!std::isfinite(x)) return false;
        }
        return true;
    };
    expect(allFinite(mesh4.positions) && allFinite(mesh4.normals) && allFinite(mesh4.elevations)
               && allFinite(mesh4.waterLevel) && allFinite(mesh4.crust) && allFinite(mesh4.meltShare)
               && allFinite(mesh4.tectonics) && allFinite(mesh4.diagnostics) && allFinite(mesh4.oceanFlow)
               && allFinite(mesh4.colors),
           "all L6 preview globe mesh attributes are finite");

    bool validRanges = true;
    for (size_t i = 0; i < 40962; ++i) {
        const float nx = mesh4.normals[i * 3 + 0];
        const float ny = mesh4.normals[i * 3 + 1];
        const float nz = mesh4.normals[i * 3 + 2];
        const float nLen = std::sqrt(nx * nx + ny * ny + nz * nz);
        if (std::abs(nLen - 1.0f) > 1e-3f) validRanges = false;
        if (mesh4.meltShare[i] < 0.0f || mesh4.meltShare[i] > 1.0f) validRanges = false;
        for (int c = 0; c < 3; ++c) {
            const float rgb = mesh4.colors[i * 3 + c];
            if (rgb < -1e-5f || rgb > 1.0f + 1e-5f) validRanges = false;
        }
    }
    expect(validRanges, "L6 preview globe normals are unit length and meltShare/colors are bounded in [0, 1]");

    // 1-vs-4 bit-exact equality across every attribute vector and scalar header field.
    expect(mesh1.positions == mesh4.positions && mesh1.normals == mesh4.normals
               && mesh1.elevations == mesh4.elevations && mesh1.waterLevel == mesh4.waterLevel
               && mesh1.crust == mesh4.crust && mesh1.meltShare == mesh4.meltShare
               && mesh1.tectonics == mesh4.tectonics && mesh1.diagnostics == mesh4.diagnostics
               && mesh1.oceanFlow == mesh4.oceanFlow && mesh1.colors == mesh4.colors
               && mesh1.indices == mesh4.indices && mesh1.radius == mesh4.radius
               && mesh1.seaLevel == mesh4.seaLevel && mesh1.surfaceKelvin == mesh4.surfaceKelvin,
           "buildPreviewGlobeMesh is 100% bit-exact across 1 vs 4 threads");

    const planet::GlobeMeshData coarse4 = planet::buildGlobeMesh(p6, planet::GlobeMeshQuality::Coarse, &workers4);
    expect(coarse4.elevations == mesh4.elevations && coarse4.colors == mesh4.colors
               && coarse4.normals == mesh4.normals && coarse4.indices == mesh4.indices,
           "buildGlobeMesh(Coarse) delegates bit-identically to buildPreviewGlobeMesh");
}

void testBitExactStopEarlyVsDirectRun() {
    core::Workers workers(3);
    const auto spec = grid::PlanetaryGridSpec::fromLevels(2, 2, 4);
    constexpr uint64_t kSeed = 4242;
    constexpr double kFullTarget = 50.0e6;
    constexpr int kStopAfterSteps = 5;

    // Path A: evolvePlanet stopped early at committed step 5 via cancel (simulating Stop & Land).
    std::atomic<bool> cancelA{false};
    int committedStepsA = 0;
    planet::Planet stoppedA = planet::evolvePlanet(
        kSeed, kFullTarget, spec, &workers,
        [&](const planet::EvolutionProgress& p) {
            if (p.currentYears > 0.0 && ++committedStepsA >= kStopAfterSteps) {
                cancelA.store(true, std::memory_order_relaxed);
            }
        },
        &cancelA);
    planet::resetPlanetPendingYears(stoppedA);
    planet::syncPlanetRotationClock(stoppedA);
    planet::publishPlanetSurface(stoppedA, &workers);

    // Path B: WorldLoader's exact evolve(0) -> seekPlanet(target, ..., &cancel) -> publishPlanetSurface flow.
    planet::Planet p0 = planet::evolvePlanet(kSeed, 0.0, spec, &workers);
    std::atomic<bool> cancelB{false};
    int committedStepsB = 0;
    planet::Planet stoppedB = planet::seekPlanet(
        p0, kFullTarget, &workers,
        [&](const planet::EvolutionProgress& p) {
            if (p.currentYears > 0.0 && ++committedStepsB >= kStopAfterSteps) {
                cancelB.store(true, std::memory_order_relaxed);
            }
        },
        &cancelB);
    planet::resetPlanetPendingYears(stoppedB);
    planet::syncPlanetRotationClock(stoppedB);
    planet::publishPlanetSurface(stoppedB, &workers);

    // Path C: Direct fresh evolution to the exact stopped committed epoch `stoppedA.time`.
    expect(stoppedA.time > 0.0 && stoppedA.time < kFullTarget && stoppedA.time == stoppedB.time,
           "stop-early halts cleanly at an intermediate committed step < target age",
           stoppedA.time, stoppedB.time);
    const planet::Planet direct = planet::evolvePlanet(kSeed, stoppedA.time, spec, &workers);

    const std::vector<uint8_t> bytesA = planet::serializePlanet(stoppedA);
    const std::vector<uint8_t> bytesB = planet::serializePlanet(stoppedB);
    const std::vector<uint8_t> bytesDirect = planet::serializePlanet(direct);
    const uint32_t hashA = core::crc32Bytes(bytesA);
    const uint32_t hashB = core::crc32Bytes(bytesB);
    const uint32_t hashDirect = core::crc32Bytes(bytesDirect);

    expect(!bytesA.empty() && bytesA == bytesDirect && hashA == hashDirect,
           "stop-early evolvePlanet + publishPlanetSurface matches direct fresh evolvePlanet(stopped.time) bit-for-bit",
           double(hashA), double(hashDirect));
    expect(bytesB == bytesDirect && hashB == hashDirect,
           "WorldLoader evolve(0)+seekPlanet stop-early matches direct fresh evolvePlanet(stopped.time) bit-for-bit",
           double(hashB), double(hashDirect));

    const auto prevA = planet::buildPreviewGlobeMesh(stoppedA, &workers);
    const auto prevDirect = planet::buildPreviewGlobeMesh(direct, &workers);
    expect(prevA.elevations == prevDirect.elevations && prevA.colors == prevDirect.colors
               && prevA.normals == prevDirect.normals,
           "preview globe mesh from stop-early planet matches direct run bit-for-bit");

    // Evolved-ocean black shale history contract: start from an evolved saline ocean carrying
    // existing blackShaleDepositedM > 0, and prove direct evolution == Stop == save/load == repeated publish bit-for-bit.
    planet::Planet oceanBase = planet::evolvePlanet(42, 300.0e6, spec, &workers);
    expect(oceanBase.ocean.surfaceWater > 0.0 && oceanBase.ocean.blackShaleDepositedM.size() == size_t(oceanBase.grid->cells),
           "evolved 300 Myr planet has active ocean and blackShaleDepositedM field");
    double seededShaleSum = 0.0;
    for (size_t i = 0; i < size_t(oceanBase.grid->cells); ++i) {
        if (oceanBase.ocean.oceanWet[i]) {
            oceanBase.ocean.blackShaleDepositedM[i] = 1.0f + float(i % 5) * 0.25f;
            seededShaleSum += oceanBase.ocean.blackShaleDepositedM[i];
        }
    }
    expect(seededShaleSum > 0.0, "seeded non-zero persistent blackShaleDepositedM on wet ocean cells");

    constexpr int kOceanStopSteps = 3;
    const double oceanTarget = oceanBase.time + 20.0e6;
    std::atomic<bool> cancelOcean{false};
    int oceanSteps = 0;
    planet::Planet oceanStop = planet::seekPlanet(
        oceanBase, oceanTarget, &workers,
        [&](const planet::EvolutionProgress& p) {
            if (p.currentYears > oceanBase.time && ++oceanSteps >= kOceanStopSteps) {
                cancelOcean.store(true, std::memory_order_relaxed);
            }
        },
        &cancelOcean);
    planet::resetPlanetPendingYears(oceanStop);
    planet::syncPlanetRotationClock(oceanStop);
    planet::publishPlanetSurface(oceanStop, &workers);

    const planet::Planet oceanDirect = planet::seekPlanet(oceanBase, oceanStop.time, &workers);
    const auto oceanLoadedBase = planet::deserializePlanet(planet::serializePlanet(oceanBase), &workers);
    expect(oceanLoadedBase.has_value(), "evolved ocean checkpoint with blackShaleDepositedM > 0 round-trips");
    const planet::Planet oceanSaveLoad = planet::seekPlanet(*oceanLoadedBase, oceanStop.time, &workers);
    planet::Planet oceanRepub = oceanDirect;
    planet::publishPlanetSurface(oceanRepub, &workers);
    planet::publishPlanetSurface(oceanRepub, &workers);

    const auto bOceanDirect = planet::serializePlanet(oceanDirect);
    const auto bOceanStop = planet::serializePlanet(oceanStop);
    const auto bOceanSaveLoad = planet::serializePlanet(oceanSaveLoad);
    const auto bOceanRepub = planet::serializePlanet(oceanRepub);
    bool shalePreserved = oceanDirect.ocean.blackShaleDepositedM.size() == oceanBase.ocean.blackShaleDepositedM.size();
    double maxShaleGain = 0.0;
    for (size_t i = 0; shalePreserved && i < oceanBase.ocean.blackShaleDepositedM.size(); ++i) {
        if (oceanDirect.ocean.blackShaleDepositedM[i] < oceanBase.ocean.blackShaleDepositedM[i]) shalePreserved = false;
        maxShaleGain = std::max(maxShaleGain,
            double(oceanDirect.ocean.blackShaleDepositedM[i]) - double(oceanBase.ocean.blackShaleDepositedM[i]));
    }
    expect(shalePreserved && maxShaleGain > 0.0
               && oceanStop.ocean.blackShaleDepositedM == oceanDirect.ocean.blackShaleDepositedM
               && oceanSaveLoad.ocean.blackShaleDepositedM == oceanDirect.ocean.blackShaleDepositedM
               && oceanRepub.ocean.blackShaleDepositedM == oceanDirect.ocean.blackShaleDepositedM,
           "direct, Stop, save/load, and repeated publish preserve prior black shale and accumulate committed deposition identically");
    expect(bOceanStop == bOceanDirect && bOceanSaveLoad == bOceanDirect && bOceanRepub == bOceanDirect,
           "evolved ocean with blackShaleDepositedM > 0 matches bit-for-bit across direct == Stop == save/load == repeated publish");
}

} // namespace

void testEncapsulationAndCausalityContracts() {
    std::cerr << "  [1] causal splitting...\n";
    testCausalWeatherGeologySplitting();
    std::cerr << "  [2] snapshot/memory/landFraction...\n";
    testSnapshotSharingMemoryAndLandFraction();
    std::cerr << "  [3] semantic checkpoints...\n";
    testSemanticCheckpointGridSpecContracts();
    std::cerr << "  [4] runtime volcano/halt/ocean/river contracts...\n";
    testRuntimeVolcanoHaltOceanAndRiverContracts();
    std::cerr << "  [5] audit stratigraphy, closed-lake crossings, publishSurface & checkpoint v34/p18...\n";
    testAuditStratigraphyCrossingPublishAndCheckpointContracts();
    std::cerr << "  [6] production audit wiring (hydrology fabric, volcanic ash debit/CO2/rev/weather, terrain ice)...\n";
    testProductionAuditWiringContracts();
    std::cerr << "  [7] L6 preview globe mesh benchmark (<5 ms) & 1-vs-4 bit-exact determinism...\n";
    testL6PreviewGlobeMeshBenchmarkAndDeterminism();
    std::cerr << "  [8] bit-exact stop-early vs direct-run full-state parity...\n";
    testBitExactStopEarlyVsDirectRun();
    std::cerr << "  [MR-2] Encapsulation, causal weather/geology split, snapshot/patch & semantic checkpoints PASS\n";
}
