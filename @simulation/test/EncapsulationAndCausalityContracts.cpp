#include "astronomy/constant/Sky.hpp"
#include "grid/type/PlanetaryGrids.hpp"
#include "hydrology/fn/RiversInternal.hpp"
#include "ocean/constant/SeaLevel.hpp"
#include "planet/fn/Checkpoint.hpp"
#include "planet/fn/Planet.hpp"
#include "planet/fn/PlanetInternal.hpp"
#include "planet/fn/SurfaceContext.hpp"
#include "planet/fn/WorldQuery.hpp"
#include "planet/fn/WorldSnapshot.hpp"
#include "profile/fn/StepProfile.hpp"
#include "weather/constant/Weather.hpp"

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
        planet::stepWorldWeather(broken.air, broken.planet, broken.geoSites, sub, step);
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
        const astronomy::Instant sub{
            .epoch = worker.instant.epoch,
            .seconds = worker.air.timeSeconds,
            .age = worker.instant.age};
        planet::stepWorldWeather(worker.air, worker.planet, worker.geoSites, sub, step);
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
    planet::Planet p = planet::evolvePlanet(42, 10.0e6, 2);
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
    planet::Planet p = planet::evolvePlanet(4242, 10.0e6, 2);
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
        planet::World dated = planet::makeWorld(planet::evolvePlanet(42, 15.0e6, 2), 15.0e6, 16);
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
        planet::Planet flat = planet::evolvePlanet(42, 0.0, 2);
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
        planet::Planet rp = planet::evolvePlanet(4242, 10.0e6, 2);
        const auto& rg = *rp.grid;
        const size_t rn = size_t(rg.cells);
        rp.topography.elevation.assign(rn, 500.0f);
        rp.hydrology.riverLevel.assign(rn, 500.0f);
        rp.hydrology.riverDischarge.assign(rn, 0.0f);
        rp.hydrology.mouthDischargeM3Yr.assign(rn, 0.0);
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
        expect(narrow.riverCrossings.size() == 1
                   && narrow.riverCrossings[0].reachId == uint64_t(cA + 1)
                   && narrow.riverCrossings[0].dischargeM3Yr == 1.0e9
                   && narrow.totalRunoffM3Yr == 1.0e9,
               "2 km patch over midpoint of routed edge A->B detects through-crossing with exact discharge",
               double(narrow.riverCrossings.size()), narrow.totalRunoffM3Yr);
    }

    // Verify Voronoi-area-weighted landFraction differs from unweighted cell count when cell areas vary.
    planet::Planet areaProbe = planet::evolvePlanet(77, 10.0e6, 2);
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

    // Populate all 4 authoritative HydrologyBudgetState fields + river discharge to verify
    // checkpoint parity of HydrologyBudgetState & WorldSnapshot RiverCrossingContract (isMarineOutlet, sedimentBudgetM3).
    const size_t nCells = size_t(p.grid->cells);
    p.hydrology.riverWaterBudgetM3 = 4.25e12;
    p.hydrology.riverWaterAllowanceM3.assign(nCells, 0.0);
    p.hydrology.mouthDischargeM3Yr.assign(nCells, 0.0);
    p.hydrology.sedimentBudgetM3.assign(nCells, {});
    p.hydrology.riverDischarge.assign(nCells, 0.0f);
    p.hydrology.riverWaterAllowanceM3[0] = 1.5e11;
    p.hydrology.mouthDischargeM3Yr[0] = 8.2e10;
    p.hydrology.sedimentBudgetM3[0].volumeM3 = {1.25e8, 2.5e8, 0.75e8, 0.5e8};
    p.hydrology.riverDischarge[1] = 3.1e10f;
    p.hydrology.sedimentBudgetM3[1].volumeM3 = {4.0e7, 6.0e7, 1.0e7, 2.0e7};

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
               && ok.planet->hydrology == p.hydrology,
           "checkpoint round-trips asymmetric PlanetaryGridSpec and full HydrologyBudgetState bit-identically");

    planet::World wBefore = planet::makeWorld(p, p.time, 16);
    planet::World wAfter = planet::makeWorld(*ok.planet, ok.planet->time, 16);
    const auto snapBefore = planet::publishWorldSnapshot(wBefore);
    const auto snapAfter = planet::publishWorldSnapshot(wAfter);
    expect(snapBefore.riverCrossings && snapAfter.riverCrossings
               && snapBefore.riverCrossings->size() == snapAfter.riverCrossings->size()
               && snapBefore.riverCrossings->size() >= 2,
           "WorldSnapshot RiverCrossingContract count survives checkpoint save/load");
    bool checkedMarineOutlet = false;
    for (size_t i = 0; i < snapBefore.riverCrossings->size(); ++i) {
        const auto& a = (*snapBefore.riverCrossings)[i];
        const auto& b = (*snapAfter.riverCrossings)[i];
        expect(a.reachId == b.reachId && a.isMarineOutlet == b.isMarineOutlet
                   && a.dischargeM3Yr == b.dischargeM3Yr
                   && a.sedimentBudgetM3 == b.sedimentBudgetM3,
               "WorldSnapshot RiverCrossingContract (isMarineOutlet, discharge, sedimentBudgetM3) survives checkpoint bit-identically");
        if (a.reachId == 1 && a.isMarineOutlet && a.sedimentBudgetM3 == p.hydrology.sedimentBudgetM3[0]) {
            checkedMarineOutlet = true;
        }
    }
    expect(checkedMarineOutlet, "marine outlet RiverCrossingContract with sedimentBudgetM3 verified across checkpoint");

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

} // namespace

void testEncapsulationAndCausalityContracts() {
    std::cerr << "  [1] causal splitting...\n";
    testCausalWeatherGeologySplitting();
    std::cerr << "  [2] snapshot/memory/landFraction...\n";
    testSnapshotSharingMemoryAndLandFraction();
    std::cerr << "  [3] semantic checkpoints...\n";
    testSemanticCheckpointGridSpecContracts();
    std::cerr << "  [MR-2] Encapsulation, causal weather/geology split, snapshot/patch & semantic checkpoints PASS\n";
}
