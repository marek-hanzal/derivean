// Fast (< 1 s) purity, ownership, weather-step, rotation-clock, and narrow carbon-interface contracts.
#include "astronomy/fn/DeepTime.hpp"
#include "carbon/fn/Carbon.hpp"
#include "core/service/Workers.hpp"
#include "impacts/fn/ImpactTransport.hpp"
#include "impacts/fn/Impacts.hpp"
#include "petrology/constant/Crust.hpp"
#include "planet/fn/Checkpoint.hpp"
#include "planet/fn/DeepEarthContext.hpp"
#include "planet/fn/Planet.hpp"
#include "planet/fn/PlanetHeat.hpp"
#include "planet/fn/SurfaceContext.hpp"
#include "planet/fn/WorldQuery.hpp"
#include "profile/fn/StepProfile.hpp"
#include "radiation/fn/PlanetClouds.hpp"
#include "tectonics/fn/SlabGeometry.hpp"
#include "tectonics/fn/Subduction.hpp"
#include "tectonics/fn/Tectonics.hpp"
#include "weather/constant/Weather.hpp"
#include "weather/fn/Climate.hpp"

#include <atomic>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <numeric>
#include <thread>

using namespace derivean;

namespace {

void require(bool condition, const char* message) {
    if (condition) return;
    std::cerr << "FAIL [PurityAndContracts]: " << message << '\n';
    std::exit(1);
}

void checkUnifiedWeatherStepMidStepImpact() {
    // Item 2b: Both sync advanceWorld and worker-style stepWorldWeather must integrate an impact
    // starting inside a 900 s weather interval (inactive at t0) identically.
    planet::Planet base = planet::evolvePlanet(42, 0.0, grid::PlanetaryGridSpec::fromLevels(2, 2, 4));
    base.time = 0.1e9; // Hadean bombardment rate provides procedural mid-step impacts
    planet::World wSync = planet::makeWorld(base, 0.1e9, 21);
    double t0 = 14'866'200.0;
    bool foundMidStep = false;
    for (int k = 0; k < 2000; ++k) {
        const double cand = t0 + double(k) * weather::WeatherStepSeconds;
        const auto atStart = impacts::activeImpactEvents(planet::planetImpactView(wSync.planet), cand);
        const auto inWin = impacts::impactEventsInWindow(planet::planetImpactView(wSync.planet), cand, cand + weather::WeatherStepSeconds);
        bool hasNewInside = false;
        for (const auto& ev : inWin) {
            if (ev.startSeconds > cand && ev.startSeconds < cand + weather::WeatherStepSeconds && ev.ejectaDustKg > 0.0) {
                hasNewInside = true;
                break;
            }
        }
        if (atStart.empty() && hasNewInside) {
            t0 = cand;
            foundMidStep = true;
            break;
        }
    }
    require(foundMidStep, "must find a 900 s interval containing a dust-producing impact starting strictly after t0");

    std::fill(wSync.air.dust.begin(), wSync.air.dust.end(), 0.0);
    wSync.instant.seconds = t0;
    wSync.air.timeSeconds = t0;

    planet::World wWorker = wSync;
    planet::advanceWorld(wSync, t0 + weather::WeatherStepSeconds, 1);

    const astronomy::Instant sub{.epoch = wWorker.instant.epoch, .seconds = wWorker.air.timeSeconds, .age = wWorker.instant.age};
    planet::stepWorldWeather(wWorker.air, wWorker.planet, wWorker.geoSites, sub, weather::WeatherStepSeconds, nullptr, &wWorker.volcanicFlows);

    const double syncDust = std::accumulate(wSync.air.dust.begin(), wSync.air.dust.end(), 0.0);
    const double workerDust = std::accumulate(wWorker.air.dust.begin(), wWorker.air.dust.end(), 0.0);
    require(syncDust > 0.0 && workerDust == syncDust,
            "mid-step impact starting inside 900 s weather interval must inject identical dust in sync and worker paths");
    require(wSync.air.dust == wWorker.air.dust
                && wSync.air.temperature == wWorker.air.temperature
                && wSync.air.eastWind == wWorker.air.eastWind,
            "sync advanceWorld and worker stepWorldWeather must match bit-for-bit on identical interval");
    std::cout << "  [2b] Unified weather step mid-step impact @ t0=" << t0 << " s dust=" << syncDust << " (sync == worker bit-exact)\n";
}

void checkProfilerThreadIsolationAndPureRadiation() {
    // Item 2c (Profiler): A second world evolving concurrently on another thread must leak ZERO
    // geological steps into this thread's ScopedStepProfile.
    profile::StepProfile prof{};
    std::atomic<bool> scopeEntered{false};
    std::atomic<bool> otherDone{false};
    std::thread other([&] {
        while (!scopeEntered.load(std::memory_order_acquire)) std::this_thread::yield();
        const planet::Planet p = planet::evolvePlanet(7, 4.0e6, grid::PlanetaryGridSpec::fromLevels(1, 1, 3));
        require(p.time > 0.0, "concurrent background planet evolved");
        otherDone.store(true, std::memory_order_release);
    });
    {
        const profile::ScopedStepProfile guard(&prof);
        scopeEntered.store(true, std::memory_order_release);
        while (!otherDone.load(std::memory_order_acquire)) std::this_thread::yield();
        require(prof.steps.load() == 0,
                "concurrent world evolution on another thread must leak ZERO steps into profiled thread");
        const planet::Planet own = planet::evolvePlanet(42, 4.0e6, grid::PlanetaryGridSpec::fromLevels(1, 1, 3));
        require(own.time > 0.0 && prof.steps.load() > 0,
                "profiled thread records its own geological steps inside ScopedStepProfile");
    }
    other.join();
    require(profile::activeProfile() == nullptr, "ScopedStepProfile restores previous null profile on exit");

    // Item 2c (Radiation): Identical HeatContext arguments produce identical outputs with no hidden globals.
    const planet::Planet p = planet::evolvePlanet(42, 0.0, grid::PlanetaryGridSpec::fromLevels(1, 1, 3));
    const radiation::HeatContext ctxBase = planet::planetHeatContext(p);
    radiation::HeatContext ctxBench = ctxBase;
    ctxBench.benchmark = {.fixedBondAlbedo = 0.15, .disableClouds = true};
    const radiation::DryGasColumn dry{.carbonWeightPa = 1.0e5, .oxygenWeightPa = 0.0};
    const auto cl1 = radiation::preparePlanetClouds(ctxBase, dry, 50.0, 290.0, 340.0, 0.1, true);
    const auto r1 = radiation::evaluatePlanetRadiation(ctxBase, cl1, dry, 50.0, 0.0, 290.0, 340.0, true);
    const auto clB = radiation::preparePlanetClouds(ctxBench, dry, 50.0, 290.0, 340.0, 0.1, true);
    const auto rB = radiation::evaluatePlanetRadiation(ctxBench, clB, dry, 50.0, 0.0, 290.0, 340.0, true);
    const auto cl2 = radiation::preparePlanetClouds(ctxBase, dry, 50.0, 290.0, 340.0, 0.1, true);
    const auto r2 = radiation::evaluatePlanetRadiation(ctxBase, cl2, dry, 50.0, 0.0, 290.0, 340.0, true);
    require(r1.bondAlbedo == r2.bondAlbedo && r1.outgoingWm2 == r2.outgoingWm2 && clB.stock.massKgM2() == 0.0
                && std::abs(rB.bondAlbedo - 0.15) < 1e-12,
            "radiation functions depend solely on explicit HeatContext arguments");
    std::cout << "  [2c] Thread-local ScopedStepProfile (0 leaked steps) & explicit HeatContext::benchmark verified\n";
}

void checkNarrowTypedSlabCarbonSubstepSequence() {
    // Item 3: Verify narrow typed SlabCarbonLedger updates carbonateMol synchronously after each
    // substep so substep 2 observes substep 1's reduced carbonateMol, with < 1e-12 carbon closure.
    planet::Planet p = planet::evolvePlanet(42, 0.0, grid::PlanetaryGridSpec::fromLevels(2, 2, 4));
    const grid::IcoGrid& g = *p.grid;
    const size_t n = size_t(g.cells);
    p.state.magmaOceanClosed = true;
    p.state.lithosphereM = 60'000.0;
    p.lid.solidLid.assign(n, 60'000.0f);
    p.crust.magmaShare.assign(n, 0.0f);
    p.crust.basalt.assign(n, 7000.0 * g.area[0]);
    p.crust.felsic.assign(n, 0.0);
    p.crust.sediment.assign(n, 0.0);
    p.crust.basaltSediment.assign(n, 0.0);
    p.climate.surfaceKelvin = 288.0;
    p.state.mantlePotentialKelvin = 1600.0;
    p.carbon.carbonateMol = 1.0e21;
    p.carbon.slabMol = 2.0e20;
    p.carbon.inventoryMol = carbon::atmosphericCarbonMol(planet::planetCarbonView(p))
        + p.carbon.mantleMol + p.carbon.carbonateMol + p.carbon.buriedCarbonateMol + p.carbon.slabMol;
    p.carbon.calciumInventoryMol = p.carbon.silicateCalciumMol + p.carbon.carbonateMol
        + p.carbon.buriedCarbonateMol + p.carbon.slabMol;

    // Seed an active established slab at edge 0 with convergence across two consecutive substeps.
    const auto& e0 = g.edges[0];
    p.tectonics.slabBasalt.assign(n, {});
    for (uint8_t k = 0; k < g.degree[size_t(e0.left)]; ++k) {
        if (g.cellEdges[size_t(e0.left)][k] == 0) {
            p.tectonics.slabBasalt[size_t(e0.left)][k] = 1.0e14;
            break;
        }
    }
    p.lid.velocity.assign(n, geometry::Vec3{});
    p.lid.velocity[size_t(e0.left)] = e0.normal * 0.08; // 8 cm/yr converging across edge 0
    const double carb0 = p.carbon.carbonateMol;
    const auto subCtx = planet::planetSubductionContext(p);
    std::vector<tectonics::ArcSupply> arc;
    tectonics::subductCrustInto(subCtx, 1.0e6, arc, nullptr);
    const double carb1 = p.carbon.carbonateMol;
    tectonics::subductCrustInto(subCtx, 1.0e6, arc, nullptr);
    const double carb2 = p.carbon.carbonateMol;

    require(carb1 < carb0 && carb2 < carb1,
            "narrow typed SlabCarbonLedger must decrement carbonateMol synchronously between consecutive substeps");
    const double cErr = carbon::carbonBudgetError(planet::planetCarbonView(p));
    const double caErr = carbon::calciumBudgetError(planet::planetCarbonView(p));
    require(cErr < 1.0e-12 && caErr < 1.0e-12,
            "two-substep typed SlabCarbonLedger sequence must conserve carbon and calcium to < 1e-12");
    std::cout << "  [3]  Narrow SlabCarbonLedger 2-substep sequence: carb " << carb0 << " -> " << carb1
              << " -> " << carb2 << " (cErr=" << cErr << ", caErr=" << caErr << ")\n";
}

void checkFreshResumeStopRotationAndClimateParity() {
    // Item 4b: Fresh, resume, and Stop (cancel + finalize + resume) must agree bit-for-bit on
    // committed time, pendingYears, sidereal Omega, solar dayHours, and subsequent climate step.
    constexpr double TargetAge = 1.2e7;
    const planet::Planet fresh = planet::evolvePlanet(42, TargetAge, grid::PlanetaryGridSpec::fromLevels(2, 2, 4));
    const planet::Planet mid = planet::evolvePlanet(42, 6.0e6, grid::PlanetaryGridSpec::fromLevels(2, 2, 4));
    const planet::Planet resumed = planet::seekPlanet(mid, TargetAge);

    std::atomic<bool> stopFlag{false};
    const planet::Planet stopped = planet::evolvePlanet(42, TargetAge, grid::PlanetaryGridSpec::fromLevels(2, 2, 4), nullptr,
        [&](const planet::EvolutionProgress& ev) {
            if (ev.currentYears >= 5.0e6) stopFlag.store(true, std::memory_order_relaxed);
        }, &stopFlag);

    const astronomy::PlanetaryRotation stopRot = astronomy::planetaryRotationAt(stopped.time);
    require(stopped.time >= 5.0e6 && stopped.time < TargetAge && stopped.pendingYears == 0.0,
            "Stop/cancel must leave committed time cleanly with pendingYears == 0");
    require(stopped.mantle.omega == stopRot.omegaRadPerSec && stopped.mantle.dayHours == stopRot.dayHours,
            "Stop/cancel must synchronize physical sidereal Omega and solar dayHours identically");
    // Sidereal Omega must differ from solar-day 2*pi/solarDay (verifies solar day is NOT used for Omega).
    require(std::abs(stopRot.omegaRadPerSec - 2.0 * std::numbers::pi / stopRot.solarDaySec) > 1.0e-8,
            "physical Omega uses sidereal day, distinct from solar day");

    planet::Planet stoppedPublished = stopped;
    planet::publishPlanetSurface(stoppedPublished);
    const planet::Planet fromStop = planet::seekPlanet(stoppedPublished, TargetAge);

    for (const auto& candidate : {resumed, fromStop}) {
        require(candidate.time == fresh.time && candidate.pendingYears == fresh.pendingYears,
                "fresh, resume, and resumed-from-Stop must match bit-exact time and pendingYears");
        require(candidate.mantle.omega == fresh.mantle.omega && candidate.mantle.dayHours == fresh.mantle.dayHours,
                "fresh, resume, and resumed-from-Stop must match bit-exact Omega and dayHours");
        require(candidate.topography.elevation == fresh.topography.elevation
                    && candidate.climate.temperature == fresh.climate.temperature
                    && candidate.climate.precipitation == fresh.climate.precipitation,
                "fresh, resume, and resumed-from-Stop must produce bit-exact elevation and climate");
    }
    // Verify subsequent climate step after Stop matches an identical fresh snapshot at stopped.time.
    planet::Planet freshAtStop = planet::evolvePlanet(42, stopped.time, grid::PlanetaryGridSpec::fromLevels(2, 2, 4));
    auto cStop = planet::planetClimateContext(stoppedPublished);
    auto cFresh = planet::planetClimateContext(freshAtStop);
    weather::updateMeanRain(cStop);
    weather::updateMeanRain(cFresh);
    require(stoppedPublished.climate.temperature == freshAtStop.climate.temperature
                && stoppedPublished.climate.precipitation == freshAtStop.climate.precipitation,
            "climate step after Stop must match fresh snapshot at the same committed time bit-for-bit");
    std::cout << "  [4b] fresh == resume == Stop+resume bit-exact (t=" << (fresh.time / 1e6)
              << " Myr, omega=" << fresh.mantle.omega << " rad/s, day=" << fresh.mantle.dayHours << " h)\n";
}

void checkCheckpointVersioningEventLedgerAndSlabDefaultDip() {
    // Prior-physics checkpoints (v4 and v5) must be explicitly rejected under PhysicsModelVersion >= 6.
    require(planet::PhysicsModelVersion >= 6u, "PhysicsModelVersion bumped to >= 6 after physics model changes");
    planet::Planet p = planet::evolvePlanet(42, 0.0, grid::PlanetaryGridSpec::fromLevels(1, 1, 3));
    for (uint32_t oldVer : {4u, planet::PhysicsModelVersion - 1u}) {
        const auto oldPhysicsBytes = planet::serializePlanet(p, oldVer);
        const auto mismatch = planet::loadCheckpoint(oldPhysicsBytes);
        require(mismatch.status == planet::CheckpointStatus::PhysicsModelMismatch
                    && mismatch.header.has_value()
                    && mismatch.header->physicsModelVersion == oldVer
                    && !mismatch.planet.has_value(),
                "checkpoint from prior PhysicsModelVersion must fail with PhysicsModelMismatch");
    }
    // Current-version checkpoint round-trips bit-exact and resumes identically to a fresh run.
    const auto curBytes = planet::serializePlanet(p);
    const auto curLoad = planet::loadCheckpoint(curBytes);
    require(curLoad.status == planet::CheckpointStatus::Ok && curLoad.planet.has_value()
                && curLoad.header.has_value() && curLoad.header->physicsModelVersion == planet::PhysicsModelVersion
                && curLoad.planet->topography.elevation == p.topography.elevation,
            "current PhysicsModelVersion checkpoint must round-trip bit-exact");

    // Pass 2 Item 3: Omitted dipRad and explicit SlabDefaultDipRad must yield bit-exact geometry & bending.
    require(tectonics::slabBendRadiusM() == tectonics::slabBendRadiusM(petrology::SlabDefaultDipRad)
                && tectonics::slabBendingForceNPerM(15'000.0, 30'000.0)
                    == tectonics::slabBendingForceNPerM(15'000.0, 30'000.0, petrology::SlabDefaultDipRad)
                && tectonics::slabHingeResistanceNPerM(15'000.0, 30'000.0)
                    == tectonics::slabHingeResistanceNPerM(15'000.0, 30'000.0, petrology::SlabDefaultDipRad),
            "omitted dipRad and explicit SlabDefaultDipRad must produce identical slab geometry and resistance");

    // Pass 2 Items 4 & 5: EventLedger deterministic (age, id) sort and eviction-proof cooldown across checkpoint.
    p.events = {};
    const geometry::Vec3 dir{1.0, 0.0, 0.0};
    magmatism::ProvinceEruptionPulse p10{};
    p10.eruption = {.kind = magmatism::ProvinceEruptionKind::LargeIgneousProvince, .ageYears = 10.0e6, .unitDir = dir,
                    .thermalEnergyJ = 1.0e24, .eruptedMassKg = 1.0e15, .eruptedKm3 = 5.0e5};
    p10.minCosSeparation = 0.9;
    p10.maxTimeGapYears = 5.0e6;
    p10.minNewVolumeKm3 = 1.0e4;
    require(p.events.recordOrMerge(p10), "eruption at 10 Myr records");
    p.events.record(impacts::ImpactShock{.ageYears = 11.0e6, .unitDir = dir, .kineticEnergyJ = 1.0e23,
                                         .ejectaMassKg = 1.0e14, .craterDiameterKm = 180.0});
    magmatism::ProvinceEruptionPulse p12 = p10;
    p12.eruption.ageYears = 12.0e6;
    require(p.events.recordOrMerge(p12), "merged eruption at 12 Myr updates and reorders");
    require(p.events.events.size() == 2
                && planet::eventAgeYears(p.events.events[0].payload) == 11.0e6
                && planet::eventAgeYears(p.events.events[1].payload) == 12.0e6,
            "EventLedger must stay deterministically ordered by (ageYears, id) after merge");
    const tectonics::MegathrustRupture q0{.ageYears = 20.0e6, .unitDir = dir, .seismicEnergyJ = 1.0e19,
                                          .rupturedMassKg = 1.0e14, .momentMagnitudeMw = 9.1};
    require(p.events.recordMegathrust(q0), "first megathrust accepted");
    for (int k = 0; k < int(planet::EventLedger::MaxStoredEvents); ++k) {
        p.events.record(impacts::ImpactShock{.ageYears = 20.0e6 + double(k + 1) * 1000.0, .unitDir = dir,
                                             .kineticEnergyJ = 1.0e22, .ejectaMassKg = 1.0e13, .craterDiameterKm = 50.0});
    }
    auto qSoon = q0;
    qSoon.ageYears = 21.0e6;
    require(!p.events.recordMegathrust(qSoon),
            "evicting megathrust with 512 impacts must NOT reset the 24 Myr cooldown");
    const auto reloaded = planet::deserializePlanet(planet::serializePlanet(p));
    require(reloaded.has_value() && reloaded->events == p.events, "EventLedger round-trips bit-exact");
    planet::Planet after = *reloaded;
    auto qAfter = q0;
    qAfter.ageYears = 20.0e6 + tectonics::DeepSlabResidenceYears + 1.0e6;
    require(!after.events.recordMegathrust(qSoon) && after.events.recordMegathrust(qAfter),
            "eviction-proof megathrust cooldown persists across checkpoint serialization");
    std::cout << "  [P2] Checkpoint v4 rejection, EventLedger sort/cooldown, and SlabDefaultDipRad parity verified\n";
}

} // namespace

void testPurityAndContracts() {
    checkUnifiedWeatherStepMidStepImpact();
    checkProfilerThreadIsolationAndPureRadiation();
    checkNarrowTypedSlabCarbonSubstepSequence();
    checkFreshResumeStopRotationAndClimateParity();
    checkCheckpointVersioningEventLedgerAndSlabDefaultDip();
}
