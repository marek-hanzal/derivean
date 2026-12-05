// Quantitative paper-truth benchmarks for @simulation/src/{hydrology,impacts,volcanism,seismology}/ (Wave 3).
// Locks Collins, Melosh & Marcus (2005) / Holsapple (1993) impact cratering, breakup I_f, and Eq. 55 airblast,
// Davy & Lague (2009) / Ferguson & Church (2004) fluvial settling, VolcanicOptics exact Gaussian ray integral,
// and Joyner & Boore (1981) PGA attenuation.
#include "core/fn/Exact.hpp"
#include "core/service/Workers.hpp"
#include "geometry/constant/Sphere.hpp"
#include "grid/fn/IcoGrid.hpp"
#include "hydrology/constant/Fluvial.hpp"
#include "hydrology/fn/RiversInternal.hpp"
#include "impacts/fn/ImpactTransport.hpp"
#include "impacts/fn/Impacts.hpp"
#include "physics/constant/Earth.hpp"
#include "planet/fn/Checkpoint.hpp"
#include "planet/fn/EventLedger.hpp"
#include "planet/fn/Planet.hpp"
#include "planet/type/World.hpp"
#include "seismology/fn/GeoEvents.hpp"
#include "volcanism/fn/VolcanicAsh.hpp"
#include "weather/type/SpectralAir.hpp"

#include <cmath>
#include <cstdlib>
#include <iostream>
#include <numbers>
#include <vector>

using namespace derivean;

namespace {

void require(bool condition, const char* message) {
    if (condition) return;
    std::cerr << "SurfaceEventsBenchmarks failed: " << message << '\n';
    std::exit(1);
}

void requireNear(double got, double expected, double relTol, const char* label) {
    const double scale = std::max(1.0e-30, std::abs(expected));
    const double relErr = std::abs(got - expected) / scale;
    if (relErr <= relTol) return;
    std::cerr << "SurfaceEventsBenchmarks failed [" << label << "]: got=" << got
              << " expected=" << expected << " relErr=" << relErr << " tol=" << relTol << '\n';
    std::exit(1);
}

void checkCollinsImpactScalingAndAirblast() {
    // Collins, Melosh & Marcus (2005) / Holsapple (1993) vacuum crater benchmarks.
    impacts::ImpactEnvironment vac{};
    vac.airDensityKgM3 = 0.0;
    vac.rockDensityKgM3 = 2700.0;
    vac.gravityMs2 = 9.81;

    // 1. Barringer-scale iron (50 m, 12.8 km/s, 45 deg, simple crater).
    const auto barringer = impacts::computeImpactScaling(50.0, 12.8, 45.0, impacts::ImpactorKind::Iron, vac);
    require(!barringer.airburst && barringer.transientDiameterM > 0.0, "Barringer forms ground crater");
    requireNear(barringer.energyJoules, 4.1821e16, 1.0e-3, "Barringer energy 10 Mt");
    requireNear(barringer.transientDiameterM, 1209.0, 2.0e-3, "Barringer Holsapple D_tc");
    requireNear(barringer.finalDiameterM, 1511.3, 2.0e-3, "Barringer simple D_fr");
    requireNear(barringer.fireballRadiusM, 694.2, 2.0e-3, "Barringer Collins Eq. 32 R_f");

    // 2. Ries-scale stony (1.5 km, 20 km/s, 45 deg, complex crater).
    const auto ries = impacts::computeImpactScaling(1500.0, 20.0, 45.0, impacts::ImpactorKind::Stony, vac);
    requireNear(ries.transientDiameterM, 15189.7, 2.0e-3, "Ries Holsapple D_tc");
    requireNear(ries.finalDiameterM, 21760.5, 2.0e-3, "Ries complex D_fr");
    requireNear(ries.depthM, 1007.8, 2.0e-3, "Ries complex depth");

    // 3. Chicxulub-scale stony (10 km, 20 km/s, 60 deg, complex basin).
    const auto chicx = impacts::computeImpactScaling(10000.0, 20.0, 60.0, impacts::ImpactorKind::Stony, vac);
    requireNear(chicx.transientDiameterM, 71375.2, 2.0e-3, "Chicxulub D_tc");
    requireNear(chicx.finalDiameterM, 125033.1, 2.0e-3, "Chicxulub D_fr");

    // 4. Bug 1.3 lock: Collins Eqs. 9-11 I_f parameter — 5 m iron at 15 km/s, 45 deg has I_f = 1.049 >= 1 (NO breakup!).
    impacts::ImpactEnvironment earthAtm{};
    earthAtm.airDensityKgM3 = 1.225;
    earthAtm.scaleHeightM = 8000.0;
    const auto iron5m = impacts::computeImpactScaling(5.0, 15.0, 45.0, impacts::ImpactorKind::Iron, earthAtm);
    require(!iron5m.airburst && iron5m.surfaceVelocityMs > 5000.0,
            "Collins05 Eqs. 9-11: 5 m iron (I_f = 1.049 >= 1) survives intact without atmospheric breakup");

    // 5. Bug 1.4 lock: High-altitude Chelyabinsk airburst (500 kt, z_b = 29.7 km => z_b1 = 3742 m >= 550 m)
    //    must obey Collins Eq. 55 (~161 Pa at ground zero), NOT surface-burst curve (~1610 Pa, 10x error!).
    impacts::ImpactEvent chely{};
    chely.id = 1;
    chely.startSeconds = 0.0;
    chely.durationSec = 300.0;
    chely.unitDir = {1.0, 0.0, 0.0};
    chely.airburstAltM = 29'700.0;
    chely.tntKilotons = 500.0;
    chely.energyJoules = 500.0 * 4.184e12;
    chely.fireballRadiusM = 0.002 * core::exact::cbrt(chely.energyJoules);
    chely.peakThermalJ = 3.0e-3 * chely.energyJoules;
    // Sample at peak envelope just after acoustic arrival (t = 29700 / 340 + 0.18 s).
    const double tArrival = 29'700.0 / 340.0 + 0.18;
    const auto eff = impacts::impactEffectAt({chely}, chely.unitDir, tArrival);
    require(eff.blastOverpressurePa > 130.0 && eff.blastOverpressurePa < 180.0,
            "Collins05 Eq. 55 high-altitude Chelyabinsk airburst overpressure ~161 Pa (not 1610 Pa surface curve)");
}

void checkVolcanicOpticsGaussianIntegral() {
    // Bug 1.1 lock: unclamped perpendicular distance in ash puff sun-ray integral.
    // Vertical sun (+x) at observer (+1 sigma_z above puff center along +x):
    // exact normalized integral is 0.5 * erfc(1 / sqrt(2)) = 0.158655 (NOT e^-0.5 * 0.158655 = 0.096229!).
    weather::SpectralAir air{};
    weather::VolcanicAshPuff puff{};
    puff.unitDir = {1.0, 0.0, 0.0};
    puff.altitudeM = 10'000.0;
    puff.sigmaM = 10'000.0; // verticalSigma(10 km) = clamp(0.12 * 10000, 180, 1800) = 1200 m
    puff.massKg = 1.0e9;
    puff.grain = 0; // AshGrains[0] fine ash
    air.volcanic.puffs.push_back(puff);
    // Compare tau at observer altitude == puff center (midpoint = 0, exact 0.5) vs +1 sigma_z above (midpoint = -1):
    // Ratio tau(+1 sigma_z) / tau(0) MUST equal erfc(1/sqrt(2)) / erfc(0) = erfc(1/sqrt(2)) = 0.3173105!
    const double transMid = volcanism::volcanicSunTransmissionAt(air, {}, puff.unitDir, 10'000.0, puff.unitDir, 0.0);
    const double transAbove = volcanism::volcanicSunTransmissionAt(air, {}, puff.unitDir, 11'200.0, puff.unitDir, 0.0);
    const double tauMid = -core::exact::log(transMid);
    const double tauAbove = -core::exact::log(transAbove);
    const double expectedRatio = core::exact::erfc(std::numbers::sqrt2 * 0.5); // 0.3173105
    require(tauMid > 1.0e-5, "Ash puff produces measurable optical depth");
    requireNear(tauAbove / tauMid, expectedRatio, 1.0e-5,
                "VolcanicOptics sun-ray Gaussian integral above puff center matches exact erfc(1/sqrt(2))");
}

void checkSeismologyJoynerBooreAndKanamori() {
    // Joyner & Boore (1981) PGA attenuation & Kanamori (1977) / Hanks & Kanamori (1979) energy scaling.
    // Check Mw 7.0 event at 0 km and 100 km: exact Joyner-Boore ratio PGA(100)/PGA(0) = 0.029253 / 0.69353.
    seismology::GeoEvent ev{};
    ev.id = 1;
    ev.startSeconds = 0.0;
    ev.unitDir = {1.0, 0.0, 0.0};
    ev.magnitude = 7.0;
    ev.durationSec = 120.0;
    const double angle100 = 100'000.0 / 6'371'000.0;
    const geometry::Vec3 obs100{std::cos(angle100), std::sin(angle100), 0.0};
    // Sample at peak envelope tau = 2.5 s (S-wave arrives at t=0 at epicenter, t=100/3.5 = 28.57 s at 100 km).
    const auto s0 = seismology::seismicShakingAt({ev}, ev.unitDir, 2.5);
    const auto s100 = seismology::seismicShakingAt({ev}, obs100, 100.0 / 3.5 + 2.5);
    require(s0.pgaG > 0.45 && s0.pgaG < 0.75, "Joyner-Boore Mw 7.0 epicentral PGA ~0.55-0.69 g");
    requireNear(s100.pgaG / s0.pgaG, 0.029253 / 0.69353, 2.0e-2, "Joyner-Boore 100 km attenuation ratio");

    // External-audit P3 #9 lock: Exact Rouse (1937) / van Rijn (1984) / Davy & Lague (2009) §4.1
    // depth-averaged suspended concentration ratio d*(P) at reference bed-layer beta = 0.05 (1 <= d* <= 20).
    requireNear(hydrology::detail::rouseConcentrationRatio(0.0), 1.0, 1.0e-5, "Rouse d*(0) = 1.0");
    requireNear(hydrology::detail::rouseConcentrationRatio(0.5), 3.240136, 1.0e-4, "Rouse d*(0.5) at beta=0.05");
    requireNear(hydrology::detail::rouseConcentrationRatio(1.0), 6.342356, 1.0e-4, "Rouse d*(1.0) at beta=0.05");
    requireNear(hydrology::detail::rouseConcentrationRatio(2.0), 11.278242, 1.0e-4, "Rouse d*(2.0) at beta=0.05");
    requireNear(hydrology::detail::rouseConcentrationRatio(100.0), 19.810098, 1.0e-4, "Rouse d*(100) approaches 1/beta=20");
    const double wsSiltMs = hydrology::detail::fergusonChurchSettlingMs(1.0 / 32'000.0, 2835.0, 1000.0);
    const double qYr = 1000.0 * 31'557'600.0;
    const double wCh = hydrology::detail::riverChannelWidthM(qYr, 0.0);
    const double vEffYr = hydrology::detail::channelEffectiveSettlingMYr(qYr, wCh, 1.0e-3);
    const double wsYr = wsSiltMs * 31'557'600.0;
    require(vEffYr >= wsYr && vEffYr < 1.15 * wsYr,
            "Davy & Lague (2009) §4.1 turbulent silt settling d* >= 1 (never inverted)");
    const double vCalmZero = hydrology::detail::channelEffectiveSettlingMYr(qYr, wCh, 0.0);
    const double vCalmTiny = hydrology::detail::channelEffectiveSettlingMYr(qYr, wCh, 1.0e-24);
    requireNear(vCalmZero, 20.0 * wsYr, 1.0e-9, "calm-water settling reaches exact 1/beta * w_s = 20 * w_s");
    requireNear(vCalmZero, vCalmTiny, 1.0e-3,
                "Davy & Lague (2009) §4.1 calm-water settling is continuous at slope -> 0+");

    // Wave 5 Block C lock: Paola et al. (1992) / Parker (2004) bankfull flood intermittency
    // I_f = 0.005 gives physical mountain silt transport length L_s ~ 500-2000 km (> 75% L5
    // export so mountains never self-bury) while dead-flat coastal deltas still trap > 40%.
    const double qMtnYr = 500.0 * 31'557'600.0;
    const double wMtn = hydrology::detail::riverChannelWidthM(qMtnYr, 0.0);
    const double vMtn = hydrology::BankfullFloodIntermittency * hydrology::detail::channelEffectiveSettlingMYr(qMtnYr, wMtn, 5.0e-3);
    const double lsMtnM = qMtnYr / (wMtn * vMtn);
    require(lsMtnM > 500'000.0 && lsMtnM < 2'000'000.0,
            "Paola92/Davy-Lague09 mountain silt transport length L_s lies in 500-2000 km");
    const double effAreaMtn = wMtn * 223'000.0 * (vMtn / hydrology::FluvialSettlingMPerYear);
    const auto passMtn = hydrology::sedimentPassage(qMtnYr, effAreaMtn);
    require(passMtn.local > 0.80, "steep L5 mountain reach exports >80% of eroded bedrock (no self-burial)");
    const double vDelta = hydrology::BankfullFloodIntermittency * hydrology::detail::channelEffectiveSettlingMYr(qMtnYr, wMtn, 0.0);
    const double effAreaDelta = wMtn * 223'000.0 * (vDelta / hydrology::FluvialSettlingMPerYear);
    const auto passDelta = hydrology::sedimentPassage(qMtnYr, effAreaDelta);
    require(passDelta.incoming < 0.20, "flat L5 coastal delta traps >80% of incoming fluvial silt");
}

void checkDeepTimeShocksAndDeterminism() {
    const auto spec = grid::PlanetaryGridSpec::fromLevels(2, 2, 4);
    planet::Planet p1a = planet::evolvePlanet(42, 20.0e6, spec, nullptr);
    planet::Planet p1b = planet::evolvePlanet(42, 20.0e6, spec, nullptr);
    core::Workers workers4(4);
    planet::Planet p4 = planet::evolvePlanet(42, 20.0e6, spec, &workers4);

    const auto shocks1a = planet::planetDeepTimeShocks(p1a);
    const auto shocks1b = planet::planetDeepTimeShocks(p1b);
    const auto shocks4 = planet::planetDeepTimeShocks(p4);
    require(!shocks1a.empty(), "20 Myr evolution populates DeepTimeShock records");
    require(shocks1a == shocks1b && shocks1a == shocks4 && p1a.events == p4.events,
            "DeepTimeShock list is bit-exact deterministic across repeated runs and 1-vs-4 workers");

    bool sawImpact = false;
    for (const auto& s : shocks1a) {
        if (s.kind == planet::ShockKind::LargeImpact) {
            sawImpact = true;
            require(s.radiusM > 0.0 && s.emittedAshKg > 0.0 && s.emittedCo2Mol > 0.0 && s.energyJ > 0.0,
                    "LargeImpact shock populates positive radiusM, emittedAshKg, emittedCo2Mol, and energyJ");
        } else if (s.kind == planet::ShockKind::SuperEruption || s.kind == planet::ShockKind::LargeIgneousProvince) {
            require(s.radiusM > 0.0 && s.emittedAshKg > 0.0 && s.emittedCo2Mol > 0.0 && s.volumeM3 > 0.0,
                    "Volcanic shock populates positive radiusM, emittedAshKg, emittedCo2Mol, and volumeM3");
        }
    }
    require(sawImpact, "Hadean 20 Myr evolution records at least one LargeImpact shock");

    // Verify deterministic MegafloodOutburst hook and category-balanced selection under heavy SUP flooding.
    const auto f1 = planet::recordMegafloodShock(p1a, 21.0e6, {0.0, 1.0, 0.0}, 3.7e15, 1.0e8, 3.6e22);
    const auto f4 = planet::recordMegafloodShock(p4, 21.0e6, {0.0, 1.0, 0.0}, 3.7e15, 1.0e8, 3.6e22);
    require(f1 == f4 && f1.kind == planet::ShockKind::MegafloodOutburst
                && f1.volumeM3 == 3.7e15 && f1.energyJ == 3.6e22 && f1.radiusM > 0.0,
            "recordMegafloodShock produces bit-exact MegafloodOutburst with physical footprint radius");

    // Verify full EventLedger (including MegafloodOutburst + emittedAshKg/emittedCo2Mol/radiusM)
    // survives v35 checkpoint round-trip bit-identically.
    const auto ckptBytes = planet::serializePlanet(p1a);
    const auto ckptRestored = planet::deserializePlanet(ckptBytes, &workers4);
    require(ckptRestored.has_value()
                && ckptRestored->events == p1a.events
                && planet::planetDeepTimeShocks(*ckptRestored) == planet::planetDeepTimeShocks(p1a),
            "EventLedger including MegafloodOutburst and derived ash/CO2/radius survives checkpoint round-trip bit-identically");

    // Flood ledger with 120 SuperEruptions after an Impact, a LIP, and a Megaflood: balanced view must keep all 4 kinds.
    planet::Planet bal{};
    bal.events.record(impacts::ImpactShock{
        .ageYears = 1.0e6, .unitDir = {1.0, 0.0, 0.0}, .kineticEnergyJ = 3.0e23,
        .ejectaMassKg = 2.0e15, .craterDiameterKm = 180.0});
    bal.events.record(magmatism::ProvinceEruption{
        .kind = magmatism::ProvinceEruptionKind::LargeIgneousProvince, .ageYears = 2.0e6,
        .unitDir = {0.0, 1.0, 0.0}, .thermalEnergyJ = 5.0e24, .eruptedMassKg = 3.0e17, .eruptedKm3 = 1.0e5});
    planet::recordMegafloodShock(bal, 3.0e6, {0.0, 0.0, 1.0}, 2.0e15, 5.0e7, 2.0e22);
    for (int i = 0; i < 120; ++i) {
        bal.events.record(magmatism::ProvinceEruption{
            .kind = magmatism::ProvinceEruptionKind::SuperEruption, .ageYears = 4.0e6 + double(i) * 1.0e4,
            .unitDir = {-1.0, 0.0, 0.0}, .thermalEnergyJ = 1.0e22, .eruptedMassKg = 3.0e15, .eruptedKm3 = 1.2e3});
    }
    const auto balanced = planet::balancedDeepTimeShocks(bal, 6);
    require(balanced.size() == 6, "balancedDeepTimeShocks returns 6 shocks");
    bool hasImp = false, hasLip = false, hasSup = false, hasFlood = false;
    for (const auto& s : balanced) {
        if (s.kind == planet::ShockKind::LargeImpact) hasImp = true;
        if (s.kind == planet::ShockKind::LargeIgneousProvince) hasLip = true;
        if (s.kind == planet::ShockKind::SuperEruption) hasSup = true;
        if (s.kind == planet::ShockKind::MegafloodOutburst) hasFlood = true;
    }
    require(hasImp && hasLip && hasSup && hasFlood,
            "balancedDeepTimeShocks preserves IMP, LIP, SUP, and MegafloodOutburst under 120 SUP eruptions");
}

void checkActiveGlobalEventsAntipodalEruptionAndTsunami() {
    planet::World world{};
    world.planet.grid = grid::makePlanetaryGrids(grid::PlanetaryGridSpec::fromLevels(2, 2, 4)).tectonic;
    const size_t n = size_t(world.planet.grid->cells);
    world.planet.ocean.surfaceWater = 1.335e18;
    world.planet.ocean.seaLevel = 0.0;
    world.planet.ocean.oceanWet.assign(n, 1);
    world.planet.topography.elevation.assign(n, -4000.0f); // uniform 4000 m abyssal ocean
    world.instant.seconds = 1000.0;

    const geometry::Vec3 observer{1.0, 0.0, 0.0};
    const geometry::Vec3 antipode{-1.0, 0.0, 0.0};

    // 1. Antipodal active volcanic eruption.
    seismology::GeoEvent eruption{};
    eruption.id = 101;
    eruption.kind = seismology::GeoEventKind::Eruption;
    eruption.unitDir = antipode;
    eruption.startSeconds = 0.0;
    eruption.durationSec = 7200.0;
    eruption.magnitude = 5.4;
    eruption.ashRateKgS = 2.5e6;
    world.activeEvents.push_back(eruption);

    // 2. Antipodal M8.4 submarine tsunami-generating earthquake.
    seismology::GeoEvent quake{};
    quake.id = 202;
    quake.kind = seismology::GeoEventKind::Earthquake;
    quake.unitDir = antipode;
    quake.startSeconds = 0.0;
    quake.durationSec = 3600.0;
    quake.magnitude = 8.4;
    quake.energyJoules = core::exact::pow(10.0, 1.5 * 8.4 + 4.8);
    quake.submarine = true;
    quake.tsunamiSource = true;
    world.activeEvents.push_back(quake);

    // 3. Major Cat 4 hurricane 90 degrees away.
    weather::StormCell hurr{};
    hurr.kind = weather::StormKind::Hurricane;
    hurr.center = {0.0, 1.0, 0.0};
    hurr.maxWind = 68.0;
    hurr.intensity = 0.95;
    hurr.radiusMax = 45'000.0;
    hurr.radiusOuter = 450'000.0;
    hurr.seed = 303;
    world.air.storms.push_back(hurr);

    const auto events = planet::queryActiveGlobalEvents(world, observer);
    const auto eventsAgain = planet::queryActiveGlobalEvents(world, observer);
    require(events == eventsAgain, "queryActiveGlobalEvents is bit-exact deterministic");
    require(events.size() == 4, "queryActiveGlobalEvents aggregates Quake, Tsunami, Storm, and Eruption");

    // Deterministic order: soonest propagating ETA first (M8.4 Quake -> Tsunami), then closest non-ETA (Storm -> Eruption).
    require(events[0].kind == planet::ActiveGlobalEventKind::MajorEarthquake
                && events[1].kind == planet::ActiveGlobalEventKind::Tsunami
                && events[2].kind == planet::ActiveGlobalEventKind::MajorStorm
                && events[3].kind == planet::ActiveGlobalEventKind::Eruption,
            "queryActiveGlobalEvents sorts propagating waves by soonest ETA ahead of non-ETA events by distance");

    const double expectedAntipodeM = std::numbers::pi * geometry::PlanetRadius;
    const double expectedAntipodeKm = expectedAntipodeM * 0.001;
    const double expectedTsunamiSpeedMs = std::sqrt(physics::Gravity * 4000.0);
    const double expectedTsunamiEtaSec = expectedAntipodeM / expectedTsunamiSpeedMs - 1000.0;
    const double expectedQuakeEtaSec = expectedAntipodeM / 3500.0 - 1000.0;

    requireNear(events[0].distanceKm, expectedAntipodeKm, 1.0e-6, "antipodal M8.4 quake distance pi*R");
    require(events[0].hasEta && !events[0].arrived, "antipodal M8.4 quake wave still propagating at t=1000s");
    requireNear(events[0].etaSeconds, expectedQuakeEtaSec, 1.0e-3, "antipodal M8.4 quake seismic ETA");

    requireNear(events[1].angularDistRad, std::numbers::pi, 1.0e-9, "antipodal tsunami angular distance pi");
    requireNear(events[1].distanceKm, expectedAntipodeKm, 1.0e-6, "antipodal tsunami great-circle distance pi*R");
    require(events[1].hasEta && !events[1].arrived, "antipodal tsunami still propagating at t=1000s");
    requireNear(events[1].etaSeconds, expectedTsunamiEtaSec, 1.0e-3,
                "antipodal tsunami shallow-water ETA = pi*R / sqrt(g * 4000m) - elapsed");

    requireNear(events[3].angularDistRad, std::numbers::pi, 1.0e-9, "antipodal eruption angular distance pi");
    requireNear(events[3].distanceKm, expectedAntipodeKm, 1.0e-6, "antipodal eruption distance pi*R");

    // Advance calendar past tsunami arrival and verify arrived state.
    world.instant.seconds = expectedAntipodeM / expectedTsunamiSpeedMs + 120.0;
    const auto arrivedEvs = planet::queryActiveGlobalEvents(world, observer);
    bool foundArrivedTsunami = false;
    for (const auto& e : arrivedEvs) {
        if (e.kind == planet::ActiveGlobalEventKind::Tsunami && e.arrived && e.etaSeconds == 0.0) {
            foundArrivedTsunami = true;
        }
    }
    require(foundArrivedTsunami, "propagating tsunami transitions to arrived=true with etaSeconds=0 after travel time");
}

} // namespace

void testSurfaceEventsBenchmarks() {
    checkCollinsImpactScalingAndAirblast();
    checkVolcanicOpticsGaussianIntegral();
    checkSeismologyJoynerBooreAndKanamori();
    checkDeepTimeShocksAndDeterminism();
    checkActiveGlobalEventsAntipodalEruptionAndTsunami();
    std::cout << "  [Papers] SurfaceEventsBenchmarks PASS (Collins05/Holsapple93 craters+I_f+Eq.55, VolcanicOptics Gaussian, Joyner-Boore81, EventLedger DeepTimeShocks + Antipodal ActiveGlobalEvents)\n";
}
