// Impact scaling, material transfer and live-effects checks share controlled strikes (559 lines).
#include "planet/fn/SurfaceContext.hpp"
#include "mantle/fn/SilicateThermal.hpp"
#include "terrain/fn/Terrain.hpp"
#include "radiation/type/HeatContext.hpp"
#include "impacts/fn/Impacts.hpp"
#include "impacts/fn/ImpactTransport.hpp"
#include "planet/fn/PlanetWater.hpp"
#include "radiation/fn/PlanetClouds.hpp"
#include "planet/fn/PlanetHeat.hpp"
#include "planet/fn/DeepEarthContext.hpp"
#include "planet/fn/Planet.hpp"
#include "planet/fn/WorldQuery.hpp"
#include "tectonics/fn/CrustWater.hpp"
#include "tectonics/fn/Tectonics.hpp"
#include "weather/fn/SpectralAir.hpp"
#include "astronomy/fn/DeepTime.hpp"
#include "astronomy/fn/Sky.hpp"
#include "geometry/constant/Sphere.hpp"
#include "chronology/constant/Timeline.hpp"
#include "physics/constant/Earth.hpp"

#include "grid/fn/IcoGrid.hpp"
#include "ocean/constant/SeaLevel.hpp"
#include "isostasy/fn/SurfaceElevation.hpp"
#include "tectonics/fn/CrustCut.hpp"
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <iostream>
#include <numbers>
#include <numeric>
#include <thread>

using namespace derivean;
using namespace derivean::planet;

namespace {

void require(bool ok, const char* msg) {
    if (ok) return;
    std::fprintf(stderr, "Impacts test FAILED: %s\n", msg);
    std::exit(1);
}

} // namespace

void testImpacts() {
    // 1. Real-world benchmark verification: Chelyabinsk, Tunguska, Barringer (Meteor Crater), Chicxulub.
    const impacts::CraterScaling chelyabinsk = impacts::computeImpactScaling(20.0, 19.0, 20.0, impacts::ImpactorKind::Stony);
    require(chelyabinsk.airburst && chelyabinsk.airburstAltM > 15000.0 && chelyabinsk.airburstAltM < 42000.0
                && chelyabinsk.finalDiameterM == 0.0 && chelyabinsk.tntKilotons > 200.0 && chelyabinsk.tntKilotons < 1200.0,
            "20 m stony bolide produces Chelyabinsk-class high-altitude airburst (~25-30 km, ~500 kt)");

    const impacts::CraterScaling tunguska = impacts::computeImpactScaling(55.0, 17.0, 35.0, impacts::ImpactorKind::Stony);
    require(tunguska.airburst && tunguska.airburstAltM > 3000.0 && tunguska.airburstAltM < 20000.0
                && tunguska.finalDiameterM == 0.0 && tunguska.tntKilotons > 3000.0,
            "55 m stony bolide produces Tunguska-class lower-atmosphere airburst (~8-12 km, multi-Mt)");

    const impacts::CraterScaling barringer = impacts::computeImpactScaling(50.0, 17.0, 45.0, impacts::ImpactorKind::Iron);
    require(!barringer.airburst && barringer.finalDiameterM > 1000.0 && barringer.finalDiameterM < 2400.0
                && barringer.centralPeakM == 0.0 && barringer.rimHeightM > 30.0,
            "50 m iron meteoroid survives atmosphere and forms Barringer-scale simple bowl crater");

    const impacts::CraterScaling chicxulub = impacts::computeImpactScaling(10000.0, 20.0, 45.0, impacts::ImpactorKind::Stony);
    require(!chicxulub.airburst && chicxulub.finalDiameterM > 80000.0 && chicxulub.finalDiameterM < 220000.0
                && chicxulub.peakRingM > 100.0 && chicxulub.meltThicknessM > 100.0,
            "10 km asteroid forms Chicxulub-scale multi-ring peak-ring basin with thick impact melt sheet");

    // The same body strikes dry rock in thin air, bursts in a dense column,
    // and deposits part of its energy in water before reaching a submerged bed.
    const auto denseAir = impacts::computeImpactScaling(50.0, 17.0, 45.0, impacts::ImpactorKind::Iron, {.airDensityKgM3 = 100.0});
    const auto dryRock = impacts::computeImpactScaling(500.0, 20.0, 45.0, impacts::ImpactorKind::Stony);
    const auto shallowSea = impacts::computeImpactScaling(500.0, 20.0, 45.0, impacts::ImpactorKind::Stony, {.waterDepthM = 400.0});
    const auto deepSea = impacts::computeImpactScaling(500.0, 20.0, 45.0, impacts::ImpactorKind::Stony, {.waterDepthM = 9000.0});
    const double injected = shallowSea.waterEnergyJoules
                          + 0.5 * shallowSea.impactorMassKg * shallowSea.rockVelocityMs * shallowSea.rockVelocityMs;
    const double atInterface = 0.5 * dryRock.impactorMassKg * dryRock.surfaceVelocityMs * dryRock.surfaceVelocityMs;
    require(denseAir.airburst && shallowSea.rockVelocityMs < shallowSea.surfaceVelocityMs
                && shallowSea.surfaceVelocityMs == dryRock.surfaceVelocityMs
                && 0.0 < shallowSea.finalDiameterM && shallowSea.finalDiameterM < dryRock.finalDiameterM
                && std::abs(injected - atInterface) < 1e-12 * atInterface
                && !deepSea.airburst && deepSea.finalDiameterM == 0.0 && deepSea.waterCavityM > shallowSea.waterCavityM,
            "air and water use separate stopping columns and a water strike can leave no penetration crater");

    // 2. Deep-time Neukum & Ivanov (1994) bombardment flux decays smoothly from Hadean/LHB to present.
    const double fluxEarly = impacts::planetaryImpactFlux(0.15e9);
    const double fluxLhb = impacts::planetaryImpactFlux(0.65e9);
    const double fluxNow = impacts::planetaryImpactFlux(4.6e9);
    require(fluxEarly > fluxLhb && fluxLhb > fluxNow * 50.0 && fluxNow >= 1.0 && fluxNow < 1.1,
            "deep-time planetary impact flux peaks in Hadean/LHB and settles to ~1.0x at 4.6 Gyr");

    // 3. Conservative finite-volume crustal excavation on IcoGrid preserves exact felsic & basalt ledgers.
    // Verify 4.6 Gyr deep-time crater retention on L2 and use a fast 200 Myr L4 evolved globe for spatial L4 checks.
    const planet::Planet ancient = evolvePlanet(42, 4.6e9, grid::PlanetaryGridSpec::fromLevels(2, 2, 4));
    require(!ancient.impacts.craters.empty(), "evolved 4.6 Gyr planet preserves deep-time impact craters");
    planet::Planet planet = evolvePlanet(42, 200.0e6, grid::PlanetaryGridSpec::fromLevels(4, 4, 6));
    require(!planet.impacts.craters.empty(), "evolved L4 planet preserves deep-time impact craters");
    planet::Planet impactColumn = planet;
    impactColumn.ocean.surfaceWater = 1.0;
    impactColumn.topography.elevation[0] = -1000.0f;
    impactColumn.ocean.seaLevel = -2000.0;
    impactColumn.ocean.marinePoolLevel.resize(impactColumn.topography.elevation.size(), ocean::DryWaterLevel);
    impactColumn.hydrology.freshwaterLevel.resize(impactColumn.topography.elevation.size(), ocean::DryWaterLevel);
    impactColumn.ocean.marinePoolLevel[0] = double(ocean::DryWaterLevel);
    impactColumn.hydrology.freshwaterLevel[0] = 250.0f;
    impactColumn.climate.weatherDatumM = 250.0;
    impactColumn.state.surfacePressurePa = 2.0e5;
    const auto column = impacts::impactEnvironment(planet::planetImpactView(impactColumn), 0);
    require(column.waterDepthM == 1250.0 &&
                std::abs(column.airDensityKgM3 * column.scaleHeightM * physics::Gravity - 2.0e5) < 1e-10,
            "impact samples atmosphere and depth at the local lake interface");

    auto sumReservoirs = [&](const planet::Planet& p) -> std::pair<double, double> {
        double fTot = p.ledger.interiorFelsic;
        double bTot = p.ledger.interiorBasalt;
        for (size_t i = 0; i < p.crust.felsic.size(); ++i) {
            fTot += p.crust.felsic[i] + p.crust.sediment[i];
            bTot += p.crust.basalt[i] + (i < p.crust.basaltSediment.size() ? p.crust.basaltSediment[i] : 0.0);
        }
        return {fTot, bTot};
    };

    // Inject a synthetic fresh 640 km LHB basin centered on cell 0 (spans L4 ~480 km cell spacing)
    // and confirm exact zero-sum excavation from cavity onto neighbor ejecta collar cells.
    const auto [fBefore, bBefore] = sumReservoirs(planet);
    const double cav0Before = planet.crust.felsic[0] + planet.crust.sediment[0] + planet.crust.basalt[0]
                            + (planet.crust.basaltSediment.empty() ? 0.0 : planet.crust.basaltSediment[0]);
    impacts::ImpactCrater synthetic{};
    synthetic.id = 0xC4A7E401ULL;
    synthetic.unitDir = planet.grid->centre[0];
    synthetic.formedAtYears = planet.time - 1.0e6;
    synthetic.radiusM = 320000.0;
    synthetic.depthM = 2800.0;
    synthetic.rimHeightM = 950.0;
    synthetic.centralPeakM = 350.0;
    synthetic.peakRingM = 620.0;
    synthetic.ejectaRadiusM = 960000.0;
    synthetic.cosReach = std::cos(synthetic.ejectaRadiusM / geometry::PlanetRadius);
    synthetic.freshness = 1.0;
    synthetic.excavatedOnGrid = false;
    planet::Planet layered = planet;
    layered.impacts.craters = {synthetic};
    const double area0 = layered.grid->area[0];
    layered.crust.magmaticCrust.resize(layered.topography.elevation.size());
    layered.crust.alteredCrust.resize(layered.topography.elevation.size());
    layered.crust.magmaticCrust[0].lava.volume = 0.0;
    layered.crust.sediment[0] = layered.crust.basaltSediment[0] = 0.0;
    layered.crust.felsic[0] = 20'000.0 * area0;
    const double intactBasalt = layered.crust.basalt[0];
    const double felsicCover = layered.crust.felsic[0];
    const float intactAge = layered.crust.crustAge[0];
    const float intactMantle = layered.mantleTemp[0];
    require([&]() { auto _c = planet::planetImpactContext(layered); return impacts::applyCratersToPlanet(_c); }() && layered.crust.felsic[0] < felsicCover && layered.crust.basalt[0] == intactBasalt
                && layered.crust.crustAge[0] == intactAge && layered.mantleTemp[0] == intactMantle,
            "excavation removes the surface layer without cutting buried basalt or replacing its thermal and age history");
    const auto placed = layered.crust.felsic;
    require(![&]() { auto _c = planet::planetImpactContext(layered); return impacts::applyCratersToPlanet(_c); }() && layered.crust.felsic == placed, "one impact can only excavate once");

    planet::Planet intruded = layered;
    intruded.impacts.craters = {synthetic};
    intruded.crust.felsic[0] = 0.0;
    intruded.crust.basalt[0] = 500.0 * area0;
    intruded.crust.alteredCrust[0] = {.residue = 3000.0 * area0};
    intruded.crust.magmaticCrust[0].intrusion.volume = 2000.0 * area0;
    require([&]() { auto _c = planet::planetImpactContext(intruded); return impacts::applyCratersToPlanet(_c); }() && intruded.crust.basalt[0] == 0.0
                && intruded.crust.magmaticCrust[0].intrusion.volume == 2000.0 * area0
                && intruded.crust.alteredCrust[0].residue == 3000.0 * area0,
            "solid ejecta cannot pass through a molten intrusion to cut a deeper layer");

    // A low-scoring new arrival still alters rock before it falls out of the inspector catalogue.
    planet::Planet crowded = layered;
    crowded.ocean.surfaceWater = 0.0;
    crowded.state.surfacePressurePa = 101325.0;
    std::fill(crowded.crust.magmaShare.begin(), crowded.crust.magmaShare.end(), 0.0f);
    std::fill(crowded.lid.velocity.begin(), crowded.lid.velocity.end(), geometry::Vec3{});
    impacts::ImpactCrater older = layered.impacts.craters.front();
    older.radiusM = 1.0e6;
    crowded.impacts.craters.assign(96, older);
    const impacts::PrimordialImpactor arrival{.id = 0xA771ULL, .arrivalYears = crowded.time + 1.0,
        .direction = synthetic.unitDir, .diameterM = 52'000.0, .velocityKmS = 25.0, .angleDeg = 90.0};
    crowded.impacts.impactors = std::make_shared<const std::vector<impacts::PrimordialImpactor>>(std::vector{arrival});
    require([&]() { auto _c = planet::planetImpactContext(crowded); return impacts::stepPlanetaryImpacts(_c, crowded.time, arrival.arrivalYears); }()
                && crowded.crust.felsic[0] < placed[0] && crowded.impacts.craters.size() == 96
                && std::none_of(crowded.impacts.craters.begin(), crowded.impacts.craters.end(),
                    [&](const auto& crater) { return crater.id == arrival.id; }),
            "an arrival changes terrain before the preserved catalogue is limited");

    const planet::Planet unexcavatedPlanet = planet;
    planet.impacts.craters.push_back(synthetic);
    const bool didExc = [&]() { auto _c = planet::planetImpactContext(planet); return impacts::applyCratersToPlanet(_c); }();
    const auto [fAfter, bAfter] = sumReservoirs(planet);
    const double cav0After = planet.crust.felsic[0] + planet.crust.sediment[0] + planet.crust.basalt[0]
                           + (planet.crust.basaltSediment.empty() ? 0.0 : planet.crust.basaltSediment[0]);
    require(didExc && planet.impacts.craters.back().excavatedOnGrid && cav0After < cav0Before,
            "fresh 640 km basin excavates cavity onto IcoGrid collar cells");
    require(std::abs(fAfter - fBefore) / std::max(1.0, fBefore) < 1e-13
                && std::abs(bAfter - bBefore) / std::max(1.0, bBefore) < 1e-13,
            "crater excavation & ejecta collar redeposition strictly conserve felsic and basalt mass");

    // 4. Continuous analytic crater relief: simple bowl & complex central peak + rim + ejecta decay.
    std::vector<impacts::ImpactCrater> simpleList;
    impacts::ImpactCrater simple{};
    simple.id = 1;
    simple.unitDir = {0.0, 0.0, 1.0};
    simple.radiusM = 600.0;
    simple.depthM = 240.0;
    simple.rimHeightM = 45.0;
    simple.ejectaRadiusM = 1860.0;
    simple.cosReach = std::cos(simple.ejectaRadiusM / geometry::PlanetRadius);
    simple.freshness = 1.0;
    simpleList.push_back(simple);

    auto dirAtDist = [](double distM) {
        const double ang = distM / geometry::PlanetRadius;
        return geometry::Vec3{std::sin(ang), 0.0, std::cos(ang)};
    };
    const impacts::ImpactRelief sCenter = impacts::evaluateImpactRelief(simpleList, dirAtDist(0.0), 0.0);
    const impacts::ImpactRelief sRim = impacts::evaluateImpactRelief(simpleList, dirAtDist(600.0), 0.0);
    const impacts::ImpactRelief sEjecta = impacts::evaluateImpactRelief(simpleList, dirAtDist(950.0), 0.0);
    const impacts::ImpactRelief sEdgeIn = impacts::evaluateImpactRelief(simpleList, dirAtDist(simple.ejectaRadiusM * 0.995), 0.0);
    const impacts::ImpactRelief sFar = impacts::evaluateImpactRelief(simpleList, dirAtDist(2500.0), 0.0);
    require(sCenter.offset < -180.0 && sRim.offset > 15.0 && sEjecta.offset > 2.0
                && std::abs(sEdgeIn.offset) < 1e-3 && sFar.offset == 0.0,
            "simple bowl crater has deep cavity, raised rim, decaying ejecta, and continuous zero boundary at ejectaRadiusM");

    // Verify sub-macro crater (< 25 km SI cutoff) does NOT falsely mark excavatedOnGrid = true.
    planet::Planet subGridPlanet = planet;
    subGridPlanet.impacts.craters.clear();
    impacts::ImpactCrater tinyBasin{};
    tinyBasin.id = 0x50B621D1ULL;
    tinyBasin.unitDir = {0.0, 1.0, 0.0};
    tinyBasin.formedAtYears = subGridPlanet.time - 1.0e6;
    tinyBasin.radiusM = 15000.0; // below fixed 25 km SI macro-excavation threshold
    tinyBasin.depthM = 1200.0;
    tinyBasin.rimHeightM = 350.0;
    tinyBasin.ejectaRadiusM = 38000.0;
    tinyBasin.cosReach = std::cos(tinyBasin.ejectaRadiusM / geometry::PlanetRadius);
    tinyBasin.freshness = 1.0;
    tinyBasin.excavatedOnGrid = false;
    subGridPlanet.impacts.craters.push_back(tinyBasin);
    const bool subExc = [&]() { auto _c = planet::planetImpactContext(subGridPlanet); return impacts::applyCratersToPlanet(_c); }();
    require(!subExc && !subGridPlanet.impacts.craters[0].excavatedOnGrid,
            "sub-grid crater with zero collar cells leaves the cell unchanged");

    // An impact marker is carried by the simulated velocity on the crust.
    planet::Planet drift = planet;
    drift.impacts.impactors.reset();
    drift.impacts.craters = {tinyBasin};
    std::fill(drift.lid.velocity.begin(), drift.lid.velocity.end(), geometry::Vec3{0.03, 0.0, 0.0});
    [&]() { auto _c = planet::planetImpactContext(drift); return impacts::stepPlanetaryImpacts(_c, drift.time, drift.time + 1.0e5); }();
    require(drift.impacts.craters.size() == 1 && drift.impacts.craters.front().unitDir.x > 0.0,
            "crater follows the velocity of its material");
    require(subGridPlanet.crust.basalt == planet.crust.basalt && subGridPlanet.crust.sediment == planet.crust.sediment,
            "an unresolved cavity cannot mutate a rock reservoir");

    std::vector<impacts::ImpactCrater> complexList;
    impacts::ImpactCrater complex{};
    complex.id = 2;
    complex.unitDir = {0.0, 0.0, 1.0};
    complex.radiusM = 8000.0;
    complex.depthM = 900.0;
    complex.rimHeightM = 240.0;
    complex.centralPeakM = 320.0;
    complex.ejectaRadiusM = 24800.0;
    complex.cosReach = std::cos(complex.ejectaRadiusM / geometry::PlanetRadius);
    complex.freshness = 1.0;
    complexList.push_back(complex);
    const impacts::ImpactRelief cPeak = impacts::evaluateImpactRelief(complexList, dirAtDist(0.0), 0.0);
    const impacts::ImpactRelief cFloor = impacts::evaluateImpactRelief(complexList, dirAtDist(3200.0), 0.0);
    require(cPeak.offset > cFloor.offset + 200.0 && cFloor.meltSheet > 0.5,
            "complex crater produces central rebound peak rising above impact melt floor");

    // 5. Live bolide optical flash vs delayed acoustic shockwave arrival (Collins et al. 2005).
    impacts::ImpactEvent live{};
    live.id = 0xB011DE01ULL;
    live.unitDir = {0.0, 0.0, 1.0};
    live.entryDir = {0.0, 0.5, 0.866};
    live.startSeconds = 1000.0;
    live.durationSec = 2400.0;
    live.tntKilotons = 450.0;
    live.airburstAltM = 24000.0;
    const geometry::Vec3 obs30km = dirAtDist(30000.0);
    const double slantM = std::hypot(30000.0, 24000.0);
    const impacts::ImpactLocalEffect atFlash = impacts::impactEffectAt({live}, obs30km, 1000.8);
    const impacts::ImpactLocalEffect atBoom = impacts::impactEffectAt({live}, obs30km, 1000.0 + slantM / 340.0 + 0.4);
    require(atFlash.flashIntensity > 0.25 && atFlash.blastOverpressurePa == 0.0,
            "bolide flashes brightly at detonation before acoustic shockwave arrives");
    require(atBoom.flashIntensity == 0.0 && atBoom.blastOverpressurePa > 200.0 && atBoom.boomEventId == live.id,
            "delayed acoustic blast overpressure arrives at sound speed ~slant/340 s later");

    impacts::ImpactEvent valleyBurst = live;
    valleyBurst.surfaceAltitudeM = -5000.0;
    valleyBurst.airburstAltM = 4000.0;
    const auto lookDown = impacts::impactEffectAt({valleyBurst}, live.unitDir, 1000.8, {}, 1000.0);
    const auto hearBelow = impacts::impactEffectAt({valleyBurst}, live.unitDir, 1000.0 + 2000.0 / 340.0 + 0.4, {}, 1000.0);
    require(lookDown.flashIntensity > 0.25 && dot(lookDown.flashDirEcef, live.unitDir) < -0.99
                && lookDown.blastOverpressurePa == 0.0 && hearBelow.boomEventId == live.id,
            "an airburst above a deep basin uses source and observer altitudes for direction and sound");

    // Compare the same scar under solid and molten surroundings. Ongoing
    // bombardment and lithospheric recycling can change snapshot counts.
    planet::Planet solid = drift;
    std::fill(solid.lid.velocity.begin(), solid.lid.velocity.end(), geometry::Vec3{});
    std::fill(solid.lid.strainRate.begin(), solid.lid.strainRate.end(), 0.0f);
    std::fill(solid.lid.solidLid.begin(), solid.lid.solidLid.end(), 60'000.0f);
    std::fill(solid.hydrology.riverDischarge.begin(), solid.hydrology.riverDischarge.end(), 0.0f);
    std::fill(solid.crust.magmaShare.begin(), solid.crust.magmaShare.end(), 0.0f);
    solid.tectonics.slabBasalt.clear();
    planet::Planet relaxed = solid;
    std::fill(relaxed.crust.magmaShare.begin(), relaxed.crust.magmaShare.end(), 1.0f);
    [&]() { auto _c = planet::planetImpactContext(solid); return impacts::stepPlanetaryImpacts(_c, drift.time, drift.time + 30.0e6); }();
    [&]() { auto _c = planet::planetImpactContext(relaxed); return impacts::stepPlanetaryImpacts(_c, drift.time, drift.time + 30.0e6); }();
    require(relaxed.impacts.craters.empty() && !solid.impacts.craters.empty() && solid.impacts.craters.front().freshness < 1.0,
            "an existing scar fades and relaxes quickly on molten terrain");

    // 7. Oblique impact angle physics: ellipticity (theta < 15 deg), uprange gouge, butterfly ejecta & Poncelet stopping.
    const impacts::CraterScaling obliqueIron = impacts::computeImpactScaling(8.0, 3.0, 10.0, impacts::ImpactorKind::Iron);
    const impacts::CraterScaling steepIron = impacts::computeImpactScaling(8.0, 3.0, 60.0, impacts::ImpactorKind::Iron);
    require(!obliqueIron.airburst && obliqueIron.ellipticity > 1.35 && steepIron.ellipticity == 1.0,
            "shallow oblique impact (< 15 deg) elongates elliptically while steep 60 deg impact stays circular");
    require(obliqueIron.gougeLengthM > 0.0 && obliqueIron.penetrationDepthM > 0.0
                && obliqueIron.survivingMassKg > 0.5 * obliqueIron.impactorMassKg,
            "low-velocity oblique iron impactor carves a gouge and arrests most of its unvaporized mass");
    require(chicxulub.survivingMassKg < 0.02 * chicxulub.impactorMassKg && chicxulub.ejectaDustKg > 1.0e13,
            "hypervelocity Chicxulub strike vaporizes/melts impactor and injects > 1e13 kg fine ejecta dust");

    // Verify butterfly ejecta (crossrange & downrange > uprange forbidden zone) and Carslaw-Jaeger melt cooling.
    impacts::ImpactCrater obCrater{};
    obCrater.id = 0x0B11C001ULL;
    obCrater.unitDir = {0.0, 0.0, 1.0};
    obCrater.impactDirTangent = {1.0, 0.0, 0.0}; // flying toward +X (downrange = +X, uprange = -X, cross = +/-Y)
    obCrater.kind = impacts::ImpactorKind::Iron;
    obCrater.formedAtYears = 4.6e9 - 50.0; // freshly formed 50 years ago
    obCrater.impactAngleDeg = 10.0;
    obCrater.ellipticity = 1.65;
    obCrater.radiusM = 5000.0;
    obCrater.depthM = 700.0;
    obCrater.rimHeightM = 200.0;
    obCrater.meltThicknessM = 240.0;
    obCrater.survivingMassKg = 5.0e7;
    obCrater.ejectaRadiusM = 20000.0;
    obCrater.cosReach = std::cos(obCrater.ejectaRadiusM / geometry::PlanetRadius);
    obCrater.freshness = 1.0;

    auto dirXY = [](double dxM, double dyM) {
        const double r = std::hypot(dxM, dyM);
        const double ang = r / geometry::PlanetRadius;
        return r > 1e-9 ? geometry::Vec3{(dxM / r) * std::sin(ang), (dyM / r) * std::sin(ang), std::cos(ang)} : geometry::Vec3{0.0, 0.0, 1.0};
    };
    const impacts::ImpactRelief ejDown = impacts::evaluateImpactRelief({obCrater}, dirXY(+9000.0, 0.0), 0.0, 4.6e9);
    const impacts::ImpactRelief ejSide = impacts::evaluateImpactRelief({obCrater}, dirXY(0.0, +7000.0), 0.0, 4.6e9);
    const impacts::ImpactRelief ejUp   = impacts::evaluateImpactRelief({obCrater}, dirXY(-9000.0, 0.0), 0.0, 4.6e9);
    require(ejDown.ejecta > ejUp.ejecta * 1.4 && ejSide.ejecta > ejUp.ejecta * 1.3,
            "oblique crater produces downrange & crossrange butterfly ejecta over uprange forbidden zone");

    // Verify strict C^0 continuity across oblique crater rim (rhoEff == 1.0), uprange gouge (xPar == 0),
    // and crossrange elliptical outer flank (rho in [2.6, 3.6]): zero vertical cliffs anywhere.
    {
        const double aSemi = obCrater.radiusM * std::sqrt(obCrater.ellipticity);
        const double bSemi = obCrater.radiusM / std::sqrt(obCrater.ellipticity);
        // Sweep across uprange (-X), downrange (+X), and crossrange (+Y) rims in 5 m steps (max jump << 15 m).
        double maxRimStep = 0.0;
        for (int dir = 0; dir < 3; ++dir) {
            const double axisLen = (dir < 2) ? aSemi : bSemi;
            const double sign = (dir == 0) ? -1.0 : 1.0;
            double prev = impacts::evaluateImpactRelief({obCrater}, dirXY(dir < 2 ? sign * (axisLen * 0.80) : 0.0,
                                                                 dir == 2 ? (axisLen * 0.80) : 0.0), 0.0, 4.6e9).offset;
            for (int k = 1; k <= 60; ++k) {
                const double s = axisLen * (0.80 + 0.40 * (double(k) / 60.0));
                const double cur = impacts::evaluateImpactRelief({obCrater}, dirXY(dir < 2 ? sign * s : 0.0,
                                                                          dir == 2 ? s : 0.0), 0.0, 4.6e9).offset;
                maxRimStep = std::max(maxRimStep, std::abs(cur - prev));
                prev = cur;
            }
        }
        // Sweep crossrange outer flank through rho in [2.6, 3.6] to ensure zero cliff at cull boundary.
        double maxFlankStep = 0.0;
        double prevFlank = impacts::evaluateImpactRelief({obCrater}, dirXY(0.0, bSemi * 2.6), 0.0, 4.6e9).offset;
        for (int k = 1; k <= 40; ++k) {
            const double s = bSemi * (2.6 + 1.0 * (double(k) / 40.0));
            const double cur = impacts::evaluateImpactRelief({obCrater}, dirXY(0.0, s), 0.0, 4.6e9).offset;
            maxFlankStep = std::max(maxFlankStep, std::abs(cur - prevFlank));
            prevFlank = cur;
        }
        // Sweep across xPar = 0 inside uprange gouge region (y = 0, x from -100 m to +100 m around crossrange rim).
        const double gMinus = impacts::evaluateImpactRelief({obCrater}, dirXY(-5.0, bSemi * 1.05), 0.0, 4.6e9).offset;
        const double gPlus  = impacts::evaluateImpactRelief({obCrater}, dirXY(+5.0, bSemi * 1.05), 0.0, 4.6e9).offset;
        require(maxRimStep < 25.0 && maxFlankStep < 2.0 && std::abs(gPlus - gMinus) < 1.0,
                "oblique elliptical crater relief is C^0-continuous across rim, crossrange flank cull, and xPar=0 gouge");
    }

    // Verify exact Poncelet (1839) / Allen et al. (1957) stopping depth without any factor-of-2 error:
    // d = (m / (C_d rho_t A)) * ln(1 + C_d rho_t v^2 / (2 R_t)) at sub-hypervelocity v = 1 km/s.
    {
        const impacts::CraterScaling slowIron = impacts::computeImpactScaling(2.0, 1.0, 90.0, impacts::ImpactorKind::Iron, {.airDensityKgM3 = 0.0});
        const double area = std::numbers::pi * 1.0 * 1.0;
        const double exactPoncelet = (slowIron.impactorMassKg / (2700.0 * area))
                                   * std::log(1.0 + (2700.0 * 1000.0 * 1000.0) / (2.0 * 5.0e7));
        require(std::abs(slowIron.penetrationDepthM - exactPoncelet) < 1e-6,
                "Poncelet stopping depth matches exact analytical integral without factor-of-2 error");
    }

    const impacts::ImpactRelief hotFloor  = impacts::evaluateImpactRelief({obCrater}, dirXY(+1500.0, 0.0), 0.0, 4.6e9);
    const impacts::ImpactRelief coldFloor = impacts::evaluateImpactRelief({obCrater}, dirXY(+1500.0, 0.0), 0.0, 4.6e9 + 50.0e6);
    require(hotFloor.residualHeatK > 50.0 && coldFloor.residualHeatK < 1.0 && hotFloor.meteoriteCore > 0.1
                && hotFloor.meteoriteCoreKind == impacts::ImpactorKind::Iron,
            "fresh melt sheet radiates Carslaw-Jaeger residual heat that cools over Myr, and downrange floor exposes arrested core");

    // 8. Fireball thermal pulse, horizon occlusion, downwind dust advection, and Beer-Lambert radiative cooling.
    impacts::ImpactEvent dustStrike{};
    dustStrike.id = 0xD0570001ULL;
    dustStrike.unitDir = {0.0, 0.0, 1.0};
    dustStrike.entryDir = {0.0, 0.7071, 0.7071};
    dustStrike.startSeconds = 2000.0;
    dustStrike.durationSec = 3600.0;
    dustStrike.energyJoules = 1.0e18; // ~240 Mt
    dustStrike.tntKilotons = 239000.0;
    dustStrike.airburstAltM = 0.0;
    dustStrike.craterDiameterM = 4500.0;
    dustStrike.fireballRadiusM = 0.002 * std::cbrt(dustStrike.energyJoules);
    dustStrike.peakThermalJ = 3.0e-3 * dustStrike.energyJoules;
    dustStrike.ejectaDustKg = 5.0e11;

    const impacts::ImpactLocalEffect nearTh = impacts::impactEffectAt({dustStrike}, dirXY(12000.0, 0.0), 2004.0, {0.0, 0.0, 0.0});
    const impacts::ImpactLocalEffect farTh  = impacts::impactEffectAt({dustStrike}, dirXY(700000.0, 0.0), 2004.0, {0.0, 0.0, 0.0});
    require(nearTh.thermalFluxWm2 > 100.0 && nearTh.thermalTempRiseK > 0.1 && farTh.thermalFluxWm2 == 0.0,
            "fireball heats nearby observers while Earth curvature occludes distant observers beyond horizon");

    // Observer at +12 km East vs -12 km West on equator under 20 m/s eastward ECEF wind ({0, +20, 0}) at t = +600 s.
    const geometry::Vec3 eqCenter{1.0, 0.0, 0.0};
    const double dAng = 12000.0 / geometry::PlanetRadius;
    const geometry::Vec3 eqEast = {std::cos(dAng), std::sin(dAng), 0.0};
    const geometry::Vec3 eqWest = {std::cos(dAng), -std::sin(dAng), 0.0};
    dustStrike.unitDir = eqCenter;
    dustStrike.ejectaDustKg = 5.0e8;
    const impacts::ImpactLocalEffect downWind = impacts::impactEffectAt({dustStrike}, eqEast, 2600.0, {0.0, 20.0, 0.0});
    const impacts::ImpactLocalEffect upWind   = impacts::impactEffectAt({dustStrike}, eqWest, 2600.0, {0.0, 20.0, 0.0});
    require(downWind.dustPlumeKgM3 > 1e-6 && downWind.dustPlumeKgM3 > upWind.dustPlumeKgM3 * 10.0,
            "impact ejecta dust puff advects downwind with local ECEF wind vector");

    // Global T16 SpectralAir ejecta dust injection cools sunlit impact column via Beer-Lambert attenuation.
    // Normalize the dry surface fixture to a 1-bar temperate atmosphere so radiative relaxation
    // timescale tau = c_p P / (4 g eps sigma T^3) reflects modern Earth rather than a multi-bar CO2 world.
    planet::Planet drySurface = planet;
    drySurface.ocean.surfaceWater = 0.0;
    drySurface.climate.surfaceKelvin = 288.0;
    drySurface.state.surfacePressurePa = 101325.0;
    drySurface.state.co2Bar = 0.0004;
    drySurface.state.bondAlbedo = 0.30;
    std::fill(drySurface.ocean.oceanWet.begin(), drySurface.ocean.oceanWet.end(), uint8_t{0});
    std::fill(drySurface.ocean.oceanMask.begin(), drySurface.ocean.oceanMask.end(), 0.0f);
    std::fill(drySurface.crust.magmaShare.begin(), drySurface.crust.magmaShare.end(), 0.0f);
    std::fill(drySurface.climate.temperature.begin(), drySurface.climate.temperature.end(), 288.0f);
    weather::SpectralAir cleanAir = weather::makeSpectralAir(planet::planetSpectralAirContext(drySurface), 16);
    weather::SpectralAir dustyAir = cleanAir;
    dustStrike.ejectaDustKg = 5.0e14; // Chicxulub-scale aerosol cloud
    const astronomy::Instant noon{.epoch = astronomy::J2000, .seconds = 86400.0 * 172.0, .age = planet.time};
    // Place strike right on the sunlit subsolar point so Beer-Lambert shortwave dimming cools strongly.
    const geometry::Vec3 sunDir = normalized(astronomy::skyAt(noon).sun);
    dustStrike.unitDir = sunDir;
    impacts::injectImpactEjectaDust(dustyAir, planet::planetImpactView(drySurface), {dustStrike}, 14400.0);
    weather::stepSpectralAir(cleanAir, planet::planetSpectralAirContext(drySurface), noon, 14400.0);
    weather::stepSpectralAir(dustyAir, planet::planetSpectralAirContext(drySurface), noon, 14400.0);
    const weather::AirSample cleanS = weather::sampleSpectralAir(cleanAir, sunDir, 0.0);
    const weather::AirSample dustyS = weather::sampleSpectralAir(dustyAir, sunDir, 0.0);
    require(dustyS.dust > cleanS.dust * 50.0 && dustyS.temperature < cleanS.temperature - 0.15,
            "global impact ejecta dust injection increases atmospheric dust and radiatively cools sunlit air");

    // 9. W4-C3: Neukum-Ivanov Chicxulub rate (~1 per 100 Myr at 2..4.6 Gyr), no 26 km Hadean cap,
    //    and authoritative melt-sheet + lithospheric damage + ocean vaporization conservation.
    {
        const auto catalog = impacts::seedPrimordialImpactors(42);
        int chicxulubLate = 0;
        int hadeanMid = 0;
        double maxHadeanDiam = 0.0;
        for (const auto& b : catalog) {
            if (b.arrivalYears >= 2.0e9 && b.arrivalYears <= 4.6e9 && b.diameterM >= 10'000.0) ++chicxulubLate;
            if (b.arrivalYears < 0.7e9) {
                maxHadeanDiam = std::max(maxHadeanDiam, b.diameterM);
                if (b.diameterM >= 10'000.0 && b.diameterM <= 22'000.0) ++hadeanMid;
            }
        }
        require(chicxulubLate >= 10 && chicxulubLate <= 55 && hadeanMid > 100 && maxHadeanDiam > 30'000.0,
                "Neukum-Ivanov Poisson catalog yields ~1 Chicxulub/100 Myr in late Earth and complete 10-22+ km Hadean SFD");

        // Post-Airy giant-basin relief: excavating a 640 km basin into 20 km felsic crust
        // leaves >1500 m post-Airy depression (not rebounding to ~450 m).
        planet::Planet basinTest = evolvePlanet(42, 0.0, grid::PlanetaryGridSpec::fromLevels(4, 4, 6));
        basinTest.climate.surfaceKelvin = 288.0;
        basinTest.state.surfaceThermalResponse = 0.0;
        basinTest.state.lithosphereM = 50'000.0;
        std::fill(basinTest.lid.solidLid.begin(), basinTest.lid.solidLid.end(), 50'000.0f);
        std::fill(basinTest.crust.magmaShare.begin(), basinTest.crust.magmaShare.end(), 0.0f);
        std::fill(basinTest.mantleTemp.begin(), basinTest.mantleTemp.end(), 0.0f);
        for (size_t i = 0; i < basinTest.crust.felsic.size(); ++i) basinTest.crust.felsic[i] = 20'000.0 * basinTest.grid->area[i];
        isostasy::updateElevation(planet::planetElevationContext(basinTest));
        const double elevBefore = basinTest.topography.elevation[0];
        basinTest.impacts.craters = {synthetic};
        require([&]() { auto _c = planet::planetImpactContext(basinTest); return impacts::applyCratersToPlanet(_c); }(), "giant basin excavates onto L4 continental grid");
        isostasy::updateElevation(planet::planetElevationContext(basinTest));
        require(elevBefore - basinTest.topography.elevation[0] > 1400.0,
                "giant basin post-Airy depression retains physical multi-km relief");

        // Mach-stem airblast continuity across r1 == rm1 (Collins et al. 2005 Eqs. 55-57).
        impacts::ImpactEvent lowBurst{};
        lowBurst.id = 0xB1A57001ULL;
        lowBurst.unitDir = {0.0, 0.0, 1.0};
        lowBurst.startSeconds = 1000.0;
        lowBurst.durationSec = 2400.0;
        lowBurst.tntKilotons = 1000.0; // ktScale = 10
        lowBurst.airburstAltM = 2000.0; // zb1 = 200 < 550 -> rm1 = 550*200/(1.2*350) = 261.905 -> r_m = 2619 m
        const double rmMeters = ((550.0 * 200.0) / (1.2 * 350.0)) * 10.0;
        const double slantL = std::hypot(rmMeters - 5.0, lowBurst.airburstAltM);
        const double slantR = std::hypot(rmMeters + 5.0, lowBurst.airburstAltM);
        const double pL = impacts::impactEffectAt({lowBurst}, dirAtDist(rmMeters - 5.0), 1000.0 + slantL / 340.0 + 0.4).blastOverpressurePa;
        const double pR = impacts::impactEffectAt({lowBurst}, dirAtDist(rmMeters + 5.0), 1000.0 + slantR / 340.0 + 0.4).blastOverpressurePa;
        require(pL > 0.0 && pR > 0.0 && std::abs(pL - pR) / std::max(pL, pR) < 0.05,
                "airburst Mach-stem and regular-reflection overpressure join continuously at rm1");

        // Brown et al. (2002) present-day live bolide cadence (~30/yr, not 306/yr) and Hadean Poisson (>8/window).
        planet::Planet liveModern = planet;
        liveModern.time = 4.6e9;
        std::vector<uint64_t> modernIds;
        for (int step = 0; step < 60 * 48; ++step) {
            for (const auto& ev : impacts::activeImpactEvents(planet::planetImpactView(liveModern), double(step) * 1800.0))
                modernIds.push_back(ev.id);
        }
        std::sort(modernIds.begin(), modernIds.end());
        modernIds.erase(std::unique(modernIds.begin(), modernIds.end()), modernIds.end());
        planet::Planet liveHadean = planet;
        liveHadean.time = 0.1e9;
        std::vector<uint64_t> hadeanIds;
        for (int step = 0; step < 8; ++step) {
            for (const auto& ev : impacts::activeImpactEvents(planet::planetImpactView(liveHadean), double(step) * 1800.0))
                hadeanIds.push_back(ev.id);
        }
        std::sort(hadeanIds.begin(), hadeanIds.end());
        hadeanIds.erase(std::unique(hadeanIds.begin(), hadeanIds.end()), hadeanIds.end());
        require(modernIds.size() <= 18 && hadeanIds.size() > 8,
                "Brown et al. live bolides follow present-day cadence and un-truncated Hadean Poisson rates");

        planet::Planet coupled = unexcavatedPlanet;
        coupled.impacts.craters.clear();
        if (coupled.crust.basalt[0] + coupled.crust.felsic[0] < 3000.0 * coupled.grid->area[0]) {
            const double addBasalt = 5000.0 * coupled.grid->area[0];
            coupled.crust.basalt[0] += addBasalt;
            coupled.ledger.initialBasalt += addBasalt;
        }
        impacts::ImpactCrater giant = synthetic;
        giant.meltThicknessM = 600.0;
        giant.energyJoules = 3.0e23; // Chicxulub-class strike
        coupled.impacts.craters.push_back(giant);
        coupled.hydrology.freshwaterCellM3.assign(coupled.grid->cells, 0.0);
        coupled.hydrology.freshwaterVolume = 0.0;
        coupled.ocean.marineCellM3.assign(coupled.grid->cells, 500.0 * coupled.grid->area[0]);
        coupled.ocean.surfaceWater = std::accumulate(coupled.ocean.marineCellM3.begin(), coupled.ocean.marineCellM3.end(), 0.0);
        coupled.ledger.waterInventory = coupled.ocean.surfaceWater + coupled.ledger.dissolvedWater +
            coupled.ledger.trappedWater + coupled.ledger.boundWater + coupled.ledger.magmaticWater +
            coupled.ledger.slabWater + coupled.ledger.iceSheetWater + coupled.ledger.escapedWater;
        const double surfaceAndBoundBefore = coupled.ocean.surfaceWater + coupled.ledger.boundWater;
        const double vaporBefore = vaporWaterVolume(coupled);
        require([&]() { auto _c = planet::planetImpactContext(coupled); return impacts::applyCratersToPlanet(_c); }() &&
                    coupled.crust.magmaticCrust[0].lava.volume + coupled.crust.magmaticCrust[0].felsic.volume > 0.0 &&
                    coupled.tectonics.damage[0] >= 0.5f &&
                    vaporWaterVolume(coupled) > vaporBefore &&
                    coupled.ocean.surfaceWater + coupled.ledger.boundWater < surfaceAndBoundBefore &&
                    tectonics::rockBudgetError(planet::planetRockBudgetInput(coupled)) < 1e-12 && waterBudgetError(coupled) < 1e-12,
                "major impact emplaces conserved melt sheet, damages lithosphere, and vaporizes ocean water");
        // Verify melt sheet enthalpy encodes molten solidus+superheat (>1200 K above surface, not 200 K).
        const auto& mc0 = coupled.crust.magmaticCrust[0];
        if (mc0.lava.volume > 0.0) {
            const double jPerKg = mc0.lava.enthalpy / (mc0.lava.volume * 2950.0);
            require(jPerKg > 1.2e6, "impact basalt melt sheet carries surface-referenced solidus+superheat enthalpy");
        }
    }

    // 10. #53 P0: Giant impact ejecta collar bounds (R >= 1,440 km) strictly preserve lo <= hi
    //     and spread ejecta smoothly over a wide Housen collar instead of a narrow high-pileup ring.
    {
        const impacts::CraterScaling giantImpact = impacts::computeImpactScaling(340'000.0, 26.0, 60.0, impacts::ImpactorKind::Stony,
                                                               {.airDensityKgM3 = 0.0});
        const double giantR = 0.5 * giantImpact.finalDiameterM;
        const double giantASemi = giantR * std::sqrt(giantImpact.ellipticity);
        require(giantR >= 1'400'000.0 && giantImpact.ejectaRadiusM >= giantASemi * 3.0
                    && giantImpact.ejectaRadiusM <= std::numbers::pi * geometry::PlanetRadius,
                "giant basin-forming impact (R >= 1,400 km) keeps ejectaRadiusM >= 3*aSemi without inverted clamp UB");

        // Even an extreme planetary-scale synthetic input must stay strictly finite and <= pi * R_p.
        const impacts::CraterScaling extremeImpact = impacts::computeImpactScaling(4'000'000.0, 30.0, 10.0, impacts::ImpactorKind::Iron,
                                                                 {.airDensityKgM3 = 0.0});
        require(std::isfinite(extremeImpact.ejectaRadiusM)
                    && extremeImpact.ejectaRadiusM > 0.0
                    && extremeImpact.ejectaRadiusM <= std::numbers::pi * geometry::PlanetRadius,
                "planetary-scale impact ejecta reach stays strictly clamped to <= pi * PlanetRadius");

        planet::Planet giantWorld = unexcavatedPlanet;
        giantWorld.impacts.craters.clear();
        for (size_t i = 0; i < giantWorld.crust.felsic.size(); ++i) {
            giantWorld.crust.felsic[i] = 20'000.0 * giantWorld.grid->area[i];
            giantWorld.crust.sediment[i] = 0.0;
            giantWorld.crust.basaltSediment[i] = 0.0;
        }
        impacts::ImpactCrater huge{};
        huge.id = 0x61A47B53ULL;
        huge.unitDir = giantWorld.grid->centre[0];
        huge.formedAtYears = giantWorld.time;
        huge.radiusM = 1'440'000.0;
        huge.depthM = 4'400.0;
        huge.rimHeightM = 2'600.0;
        huge.ejectaRadiusM = std::min(std::numbers::pi * geometry::PlanetRadius, huge.radiusM * 3.1);
        huge.cosReach = std::cos(std::min(std::numbers::pi, huge.ejectaRadiusM / geometry::PlanetRadius));
        huge.freshness = 1.0;
        giantWorld.impacts.craters.push_back(huge);
        const auto [fgBefore, bgBefore] = sumReservoirs(giantWorld);
        require([&]() { auto _c = planet::planetImpactContext(giantWorld); return impacts::applyCratersToPlanet(_c); }() && giantWorld.impacts.craters[0].excavatedOnGrid,
                "1,440 km radius giant basin excavates cleanly onto grid");
        int collarCells = 0;
        double maxDepositM = 0.0;
        for (size_t i = 0; i < giantWorld.crust.sediment.size(); ++i) {
            const double depM = (giantWorld.crust.sediment[i] + giantWorld.crust.basaltSediment[i]) / giantWorld.grid->area[i];
            if (depM > 1.0) {
                ++collarCells;
                maxDepositM = std::max(maxDepositM, depM);
            }
        }
        const auto [fgAfter, bgAfter] = sumReservoirs(giantWorld);
        require(collarCells > 100 && maxDepositM < 12'000.0
                    && std::abs(fgAfter - fgBefore) / std::max(1.0, fgBefore) < 1e-12
                    && std::abs(bgAfter - bgBefore) / std::max(1.0, bgBefore) < 1e-12,
                "1,440 km giant basin spreads ejecta smoothly over wide collar without narrow-ring pileup");
    }

    // 11. #59 Item 1: Zero double-excavation on L5-excavated craters, exact zero-net-volume
    //     sub-L5 crater projection (zero off-ledger water), and exact terrace slope derivative.
    {
        // 11a. L5-excavated giant crater adds ZERO macro cavity depression and has zero net volume.
        impacts::ImpactCrater resolved = synthetic;
        resolved.excavatedOnGrid = true;
        resolved.unitDir = {0.0, 0.0, 1.0};
        resolved.centralPeakM = 350.0;
        resolved.peakRingM = 620.0;
        const impacts::ImpactRelief resCenter = impacts::evaluateImpactRelief({resolved}, dirAtDist(0.0), 0.0);
        const impacts::ImpactRelief resCollar = impacts::evaluateImpactRelief({resolved}, dirAtDist(resolved.radiusM * 1.4), 0.0);
        require(resCenter.offset >= 0.0 && resCollar.offset == 0.0,
                "already-excavated L5 crater never double-excavates cavity or double-deposits collar");

        impacts::ImpactCrater resolvedFlat = resolved;
        resolvedFlat.centralPeakM = 0.0;
        resolvedFlat.peakRingM = 0.0;
        const impacts::ImpactRelief flatCenter = impacts::evaluateImpactRelief({resolvedFlat}, dirAtDist(0.0), 0.0);
        require(std::abs(flatCenter.offset) < 1e-12,
                "already-excavated basin without central peak has exact zero floor depression");

        // Verify zero net 2D area integral for both excavated and non-excavated craters.
        auto radialNetVolume = [&](const impacts::ImpactCrater& cr) {
            constexpr int N = 4000;
            const double rMax = cr.ejectaRadiusM;
            const double dr = rMax / double(N);
            double integral = 0.0;
            for (int k = 0; k < N; ++k) {
                const double r = (double(k) + 0.5) * dr;
                const double h = impacts::evaluateImpactRelief({cr}, dirAtDist(r), 0.0).offset;
                integral += h * 2.0 * std::numbers::pi * r * dr;
            }
            return integral;
        };
        const double simpleNetVol = radialNetVolume(simple);
        const double simpleCavVol = 0.5 * std::numbers::pi * simple.radiusM * simple.radiusM * simple.depthM;
        const double complexNetVol = radialNetVolume(complex);
        const double complexCavVol = 0.66 * std::numbers::pi * complex.radiusM * complex.radiusM * complex.depthM;
        const double resolvedNetVol = radialNetVolume(resolved);
        const double resolvedScale = std::numbers::pi * resolved.radiusM * resolved.radiusM * resolved.depthM;
        require(std::abs(simpleNetVol) < 1e-3 * simpleCavVol
                    && std::abs(complexNetVol) < 1e-3 * complexCavVol
                    && std::abs(resolvedNetVol) < 1e-3 * resolvedScale,
                "simple, complex, and L5-excavated crater profiles all conserve zero net displaced volume");

        // 11b. Submarine 1.2 km crater at fixed sea level creates zero off-ledger water volume
        //      (both deep submarine and shallow shelf where an unclamped rim would breach sea level).
        planet::Planet seaWorld = unexcavatedPlanet;
        seaWorld.impacts.craters.clear();
        seaWorld.landform.reset();
        seaWorld.volcanicDeposits.reset();
        seaWorld.ocean.seaLevel = 0.0;
        seaWorld.ocean.surfaceWater = 1.0e18;
        std::fill(seaWorld.crust.magmaShare.begin(), seaWorld.crust.magmaShare.end(), 0.0f);
        std::fill(seaWorld.ocean.oceanWet.begin(), seaWorld.ocean.oceanWet.end(), uint8_t{1});
        std::fill(seaWorld.ocean.oceanMask.begin(), seaWorld.ocean.oceanMask.end(), 1.0f);
        std::fill(seaWorld.ocean.marinePoolLevel.begin(), seaWorld.ocean.marinePoolLevel.end(), ocean::DryWaterLevel);
        std::fill(seaWorld.hydrology.freshwaterLevel.begin(), seaWorld.hydrology.freshwaterLevel.end(), ocean::DryWaterLevel);
        for (double bedDepth : {-500.0, -15.0}) {
            std::fill(seaWorld.topography.elevation.begin(), seaWorld.topography.elevation.end(), float(bedDepth));
            impacts::ImpactCrater subCrater = simple;
            subCrater.unitDir = {0.0, 0.0, 1.0};
            subCrater.radiusM = 1200.0;
            subCrater.depthM = 250.0;
            subCrater.rimHeightM = 48.0;
            subCrater.ejectaRadiusM = subCrater.radiusM * 3.1;
            subCrater.cosReach = std::cos(subCrater.ejectaRadiusM / geometry::PlanetRadius);
            subCrater.excavatedOnGrid = false;
            seaWorld.impacts.craters = {subCrater};
            constexpr int N = 600;
            const double dr = subCrater.ejectaRadiusM / double(N);
            double waterBefore = 0.0, waterAfter = 0.0;
            for (int k = 0; k < N; ++k) {
                const double r = (double(k) + 0.5) * dr;
                const double ringArea = 2.0 * std::numbers::pi * r * dr;
                const auto col = terrain::sampleTerrain(planet::planetTerrainContext(seaWorld), dirAtDist(r));
                waterBefore += std::max(0.0, seaWorld.ocean.seaLevel - bedDepth) * ringArea;
                waterAfter += std::max(0.0, seaWorld.ocean.seaLevel - col.ground) * ringArea;
            }
            const double cavRef = 0.5 * std::numbers::pi * subCrater.radiusM * subCrater.radiusM * subCrater.depthM;
            require(std::abs(waterAfter - waterBefore) < 2e-3 * cavRef,
                    "submarine 1.2 km crater creates zero off-ledger water volume at fixed sea level");
        }

        // 11b-resolved. Shallow resolved basin counterexample (flat marine bed -10 m, head 0,
        //               excavatedOnGrid = true, r = 5 km, depth = 250 m, freshness = 1, peak = 350 m):
        //               center must stay submerged and spherical-ring wet-column volume must match ledger.
        {
            impacts::ImpactCrater shallowRes{};
            shallowRes.id = 0x5900A001ULL;
            shallowRes.unitDir = {0.0, 0.0, 1.0};
            shallowRes.radiusM = 5000.0;
            shallowRes.depthM = 250.0;
            shallowRes.rimHeightM = 120.0;
            shallowRes.centralPeakM = 350.0;
            shallowRes.peakRingM = 0.0;
            shallowRes.ejectaRadiusM = shallowRes.radiusM * 3.1;
            shallowRes.cosReach = std::cos(shallowRes.ejectaRadiusM / geometry::PlanetRadius);
            shallowRes.freshness = 1.0;
            shallowRes.excavatedOnGrid = true;
            seaWorld.impacts.craters = {shallowRes};

            for (double bedDepth : {-10.0, -500.0}) {
                std::fill(seaWorld.topography.elevation.begin(), seaWorld.topography.elevation.end(), float(bedDepth));
                const auto tCtx = planet::planetTerrainContext(seaWorld);
                constexpr int N = 800;
                const double dr = shallowRes.radiusM / double(N);
                double waterBefore = 0.0, waterAfter = 0.0;
                double maxGround = -1e9;
                for (int k = 0; k < N; ++k) {
                    const double r = (double(k) + 0.5) * dr;
                    const double sinArc = std::sin(r / geometry::PlanetRadius);
                    const double ringArea = 2.0 * std::numbers::pi * geometry::PlanetRadius * sinArc * dr;
                    const auto col = terrain::sampleTerrain(tCtx, dirAtDist(r));
                    maxGround = std::max(maxGround, col.ground);
                    waterBefore += std::max(0.0, seaWorld.ocean.seaLevel - bedDepth) * ringArea;
                    waterAfter += std::max(0.0, seaWorld.ocean.seaLevel - col.ground) * ringArea;
                }
                const auto centerCol = terrain::sampleTerrain(tCtx, {0.0, 0.0, 1.0});
                const double refVol = std::numbers::pi * shallowRes.radiusM * shallowRes.radiusM * std::abs(bedDepth);
                require(maxGround <= seaWorld.ocean.seaLevel + 1e-6
                            && std::abs(waterAfter - waterBefore) < 2e-3 * refVol,
                        "already-excavated shallow marine basin preserves water ledger without breaching sea level");
                if (bedDepth < -400.0) {
                    require(centerCol.ground > bedDepth + 340.0,
                            "deep marine resolved basin retains full 350 m central rebound peak");
                } else {
                    require(centerCol.ground > bedDepth + 5.0 && centerCol.ground <= seaWorld.ocean.seaLevel + 1e-6,
                            "shallow marine resolved basin scales peak to stay submerged without off-ledger water");
                }
            }
        }

        // 11b-shoreline. Shoreline-crossing craters (both unresolved and resolved excavatedOnGrid)
        //                preserve exact wet-column volume and never invert dry/wet ledger state.
        {
            planet::Planet shoreWorld = seaWorld;
            for (size_t i = 0; i < shoreWorld.grid->cells; ++i) {
                shoreWorld.topography.elevation[i] = float(2500.0 * shoreWorld.grid->centre[i].x);
            }
            planet::Planet shoreBaseline = shoreWorld;
            shoreBaseline.impacts.craters.clear();

            for (bool isExc : {false, true}) {
                for (double shiftX : {0.0, -800.0, +800.0}) {
                    impacts::ImpactCrater shoreCrater{};
                    shoreCrater.id = isExc ? 0x5900B002ULL : 0x5900B001ULL;
                    shoreCrater.unitDir = dirXY(shiftX, 0.0);
                    shoreCrater.radiusM = isExc ? 5000.0 : 1200.0;
                    shoreCrater.depthM = 250.0;
                    shoreCrater.rimHeightM = isExc ? 120.0 : 48.0;
                    shoreCrater.centralPeakM = isExc ? 350.0 : 0.0;
                    shoreCrater.ejectaRadiusM = shoreCrater.radiusM * 3.1;
                    shoreCrater.cosReach = std::cos(shoreCrater.ejectaRadiusM / geometry::PlanetRadius);
                    shoreCrater.freshness = 1.0;
                    shoreCrater.excavatedOnGrid = isExc;
                    shoreWorld.impacts.craters = {shoreCrater};

                    const auto baseCtx = planet::planetTerrainContext(shoreBaseline);
                    const auto testCtx = planet::planetTerrainContext(shoreWorld);
                    constexpr int Nr = 40;
                    constexpr int Nth = 32;
                    const double rMax = isExc ? shoreCrater.radiusM : shoreCrater.ejectaRadiusM;
                    const double dr = rMax / double(Nr);
                    const double dTh = (2.0 * std::numbers::pi) / double(Nth);
                    double waterBefore = 0.0, waterAfter = 0.0;
                    bool wetDryInverted = false;
                    for (int ir = 0; ir < Nr; ++ir) {
                        const double r = (double(ir) + 0.5) * dr;
                        const double sectorArea = r * dr * dTh;
                        for (int it = 0; it < Nth; ++it) {
                            const double th = (double(it) + 0.5) * dTh;
                            const geometry::Vec3 p = dirXY(shiftX + r * std::cos(th), r * std::sin(th));
                            const auto c0 = terrain::sampleTerrain(baseCtx, p);
                            const auto c1 = terrain::sampleTerrain(testCtx, p);
                            const double d0 = std::max(0.0, shoreWorld.ocean.seaLevel - c0.ground);
                            const double d1 = std::max(0.0, shoreWorld.ocean.seaLevel - c1.ground);
                            if ((d0 > 0.0) != (d1 > 0.0)) wetDryInverted = true;
                            waterBefore += d0 * sectorArea;
                            waterAfter += d1 * sectorArea;
                        }
                    }
                    const double refVol = std::numbers::pi * shoreCrater.radiusM * shoreCrater.radiusM * 100.0;
                    require(!wetDryInverted && std::abs(waterAfter - waterBefore) < 1e-6 * refVol,
                            "shoreline-crossing crater preserves exact wet-column ledger without dry/wet inversion");
                }
            }
        }

        // 11b-overlap. Overlapping craters on shallow marine bed (-10 m) and shallow coastal land (+10 m)
        //              share the water-surface margin without creating off-ledger water.
        {
            impacts::ImpactCrater ovRes{};
            ovRes.id = 0x5900C001ULL;
            ovRes.unitDir = {0.0, 0.0, 1.0};
            ovRes.radiusM = 5000.0;
            ovRes.depthM = 250.0;
            ovRes.rimHeightM = 120.0;
            ovRes.centralPeakM = 350.0;
            ovRes.ejectaRadiusM = ovRes.radiusM * 3.1;
            ovRes.cosReach = std::cos(ovRes.ejectaRadiusM / geometry::PlanetRadius);
            ovRes.freshness = 1.0;
            ovRes.excavatedOnGrid = true;

            impacts::ImpactCrater ovSub = simple;
            ovSub.id = 0x5900C002ULL;
            ovSub.unitDir = dirXY(400.0, 0.0);
            ovSub.radiusM = 1200.0;
            ovSub.depthM = 250.0;
            ovSub.rimHeightM = 48.0;
            ovSub.ejectaRadiusM = ovSub.radiusM * 3.1;
            ovSub.cosReach = std::cos(ovSub.ejectaRadiusM / geometry::PlanetRadius);
            ovSub.freshness = 1.0;
            ovSub.excavatedOnGrid = false;

            impacts::ImpactCrater ovRes2 = ovRes;
            ovRes2.id = 0x5900C003ULL;
            ovRes2.unitDir = dirXY(250.0, 0.0);

            // Shallow marine overlap (-10 m bed, head 0): both mixed resolved+unresolved and resolved+resolved.
            std::fill(seaWorld.topography.elevation.begin(), seaWorld.topography.elevation.end(), -10.0f);
            for (const auto& pair : {std::vector{ovRes, ovSub}, std::vector{ovRes, ovRes2}}) {
                seaWorld.impacts.craters = pair;
                const auto tCtx = planet::planetTerrainContext(seaWorld);
                constexpr int Nr = 80;
                constexpr int Nth = 36;
                const double rMax = 5500.0;
                const double dr = rMax / double(Nr);
                const double dTh = (2.0 * std::numbers::pi) / double(Nth);
                double waterBefore = 0.0, waterAfter = 0.0;
                double maxGround = -1e9, maxReliefAbs = 0.0;
                for (int ir = 0; ir < Nr; ++ir) {
                    const double r = (double(ir) + 0.5) * dr;
                    const double sectorArea = r * dr * dTh;
                    for (int it = 0; it < Nth; ++it) {
                        const double th = (double(it) + 0.5) * dTh;
                        const auto col = terrain::sampleTerrain(tCtx, dirXY(r * std::cos(th), r * std::sin(th)));
                        maxGround = std::max(maxGround, col.ground);
                        maxReliefAbs = std::max(maxReliefAbs, std::abs(col.ground - (-10.0)));
                        waterBefore += 10.0 * sectorArea;
                        waterAfter += std::max(0.0, seaWorld.ocean.seaLevel - col.ground) * sectorArea;
                    }
                }
                const double refVol = std::numbers::pi * 5000.0 * 5000.0 * 10.0;
                require(maxGround <= seaWorld.ocean.seaLevel + 1e-6
                            && maxReliefAbs > 1.0
                            && std::abs(waterAfter - waterBefore) < 2e-3 * refVol,
                        "overlapping shallow marine craters stay submerged and conserve water ledger");
            }

            // Shallow emergent coastal plain (+10 m, oceanConnected = true): overlapping cavities stay dry.
            std::fill(seaWorld.topography.elevation.begin(), seaWorld.topography.elevation.end(), +10.0f);
            seaWorld.impacts.craters = {ovRes, ovSub};
            const auto dryCtx = planet::planetTerrainContext(seaWorld);
            double minDryGround = +1e9;
            double offLedgerWater = 0.0;
            for (int ir = 0; ir < 60; ++ir) {
                const double r = (double(ir) + 0.5) * (5500.0 / 60.0);
                for (int it = 0; it < 24; ++it) {
                    const double th = (double(it) + 0.5) * (2.0 * std::numbers::pi / 24.0);
                    const auto col = terrain::sampleTerrain(dryCtx, dirXY(r * std::cos(th), r * std::sin(th)));
                    minDryGround = std::min(minDryGround, col.ground);
                    offLedgerWater += std::max(0.0, seaWorld.ocean.seaLevel - col.ground);
                }
            }
            require(minDryGround >= seaWorld.ocean.seaLevel - 1e-6 && offLedgerWater == 0.0,
                    "overlapping coastal dry-land craters never dip below sea level or create off-ledger water");
        }

        // 11b-oblique. #59 R2 P1: Oblique impact (10 deg, ~2.4 km diameter via computeImpactScaling)
        //              into a 500 m deep sea conserves 2D water volume (comparable to vertical control,
        //              not +100M m^3), and shallow/shoreline oblique craters stay strictly ledger-safe.
        {
            const impacts::ImpactEnvironment seaEnv{.waterDepthM = 500.0};
            // Tune projectile diameter for a ~2.4 km crater from a 10 deg oblique strike into 500 m water.
            const impacts::CraterScaling obScale = impacts::computeImpactScaling(250.0, 20.0, 10.0, impacts::ImpactorKind::Iron, seaEnv);
            const impacts::CraterScaling vtScale = impacts::computeImpactScaling(125.0, 20.0, 90.0, impacts::ImpactorKind::Iron, seaEnv);
            require(!obScale.airburst && obScale.finalDiameterM > 2100.0 && obScale.finalDiameterM < 2700.0
                        && obScale.ellipticity > 1.4 && !vtScale.airburst && vtScale.finalDiameterM > 1800.0,
                    "computeImpactScaling produces ~2.4 km 10 deg oblique and vertical control submarine craters");

            auto makeCraterFromScaling = [](const impacts::CraterScaling& sc, uint64_t id, geometry::Vec3 center,
                                            geometry::Vec3 fwd) {
                impacts::ImpactCrater c{};
                c.id = id;
                c.unitDir = center;
                c.impactDirTangent = fwd;
                c.kind = impacts::ImpactorKind::Iron;
                c.impactAngleDeg = sc.angleDeg;
                c.ellipticity = sc.ellipticity;
                c.radiusM = 0.5 * sc.finalDiameterM;
                c.depthM = sc.depthM;
                c.rimHeightM = sc.rimHeightM;
                c.centralPeakM = sc.centralPeakM;
                c.peakRingM = sc.peakRingM;
                c.ejectaRadiusM = sc.ejectaRadiusM;
                c.cosReach = std::cos(std::min(std::numbers::pi, c.ejectaRadiusM / geometry::PlanetRadius));
                c.freshness = 1.0;
                c.excavatedOnGrid = false;
                return c;
            };

            auto integratePatchWaterDelta = [&](planet::Planet& w, const impacts::ImpactCrater& cr,
                                                int gridN, double& outMaxGround) {
                w.impacts.craters = {cr};
                const auto ctx = planet::planetTerrainContext(w);
                const double halfSpan = cr.ejectaRadiusM * 1.04;
                const double step = (2.0 * halfSpan) / double(gridN);
                const double cellArea = step * step;
                double deltaWater = 0.0;
                outMaxGround = -1e9;
                int32_t hint = -1;
                const double bedZ = double(w.topography.elevation[0]);
                const double baseDepth = std::max(0.0, w.ocean.seaLevel - bedZ);
                for (int iy = 0; iy < gridN; ++iy) {
                    const double y = -halfSpan + (double(iy) + 0.5) * step;
                    for (int ix = 0; ix < gridN; ++ix) {
                        const double x = -halfSpan + (double(ix) + 0.5) * step;
                        const auto col = terrain::sampleTerrain(ctx, dirXY(x, y), &hint);
                        outMaxGround = std::max(outMaxGround, col.ground);
                        deltaWater += (std::max(0.0, w.ocean.seaLevel - col.ground) - baseDepth) * cellArea;
                    }
                }
                return deltaWater;
            };

            std::fill(seaWorld.topography.elevation.begin(), seaWorld.topography.elevation.end(), -500.0f);
            const impacts::ImpactCrater obDeep = makeCraterFromScaling(obScale, 0x59020001ULL, {0.0, 0.0, 1.0}, {1.0, 0.0, 0.0});
            const impacts::ImpactCrater vtDeep = makeCraterFromScaling(vtScale, 0x59020002ULL, {0.0, 0.0, 1.0}, {0.0, 0.0, 0.0});
            double obMaxZ = -1e9, obMaxZ320 = -1e9, vtMaxZ = -1e9;
            const double obErr160 = integratePatchWaterDelta(seaWorld, obDeep, 160, obMaxZ);
            const double obErr320 = integratePatchWaterDelta(seaWorld, obDeep, 320, obMaxZ320);
            const double vtErr160 = integratePatchWaterDelta(seaWorld, vtDeep, 160, vtMaxZ);
            const double obCavRef = 0.5 * std::numbers::pi * obDeep.radiusM * obDeep.radiusM * obDeep.depthM;
            require(obMaxZ < -380.0 && obMaxZ320 < -380.0
                        && std::abs(obErr160) < 1.0e6 && std::abs(obErr160) < 2e-3 * obCavRef
                        && std::abs(obErr320) < 0.25e6 && std::abs(obErr320) < 5e-4 * obCavRef
                        && std::abs(vtErr160) < 1.0e6,
                    "10 deg oblique ~2.4 km crater in 500 m sea stays submerged with near-zero 2D off-ledger water");

            // Complex oblique crater (10 deg, D ~ 8 km, with central peak) in 1500 m sea.
            const impacts::CraterScaling obCompScale = impacts::computeImpactScaling(850.0, 20.0, 10.0, impacts::ImpactorKind::Iron, {.waterDepthM = 1500.0});
            require(!obCompScale.airburst && obCompScale.finalDiameterM > 4000.0 && obCompScale.ellipticity > 1.4,
                    "computeImpactScaling produces complex 10 deg oblique submarine crater");
            std::fill(seaWorld.topography.elevation.begin(), seaWorld.topography.elevation.end(), -1500.0f);
            const impacts::ImpactCrater obComp = makeCraterFromScaling(obCompScale, 0x59020003ULL, {0.0, 0.0, 1.0}, {1.0, 0.0, 0.0});
            double compMaxZ = -1e9;
            const double compErr120 = integratePatchWaterDelta(seaWorld, obComp, 120, compMaxZ);
            const double compCavRef = 0.66 * std::numbers::pi * obComp.radiusM * obComp.radiusM * obComp.depthM;
            require(compMaxZ < -500.0 && std::abs(compErr120) < 2e-3 * compCavRef,
                    "complex 10 deg oblique crater in deep sea conserves 2D water volume");

            // Shallow shelf (-15 m) oblique crater clamps cleanly below sea level with near-zero water error.
            std::fill(seaWorld.topography.elevation.begin(), seaWorld.topography.elevation.end(), -15.0f);
            double shallowMaxZ = -1e9;
            const double shallowErr = integratePatchWaterDelta(seaWorld, obDeep, 120, shallowMaxZ);
            require(shallowMaxZ <= seaWorld.ocean.seaLevel + 1e-6 && std::abs(shallowErr) < 2e-3 * obCavRef,
                    "shallow submerged oblique crater stays below sea level without off-ledger water");

            // Shoreline-crossing oblique crater suppresses relief completely with zero wet/dry inversion.
            planet::Planet obShore = seaWorld;
            for (size_t i = 0; i < obShore.grid->cells; ++i)
                obShore.topography.elevation[i] = float(2500.0 * obShore.grid->centre[i].x);
            planet::Planet obShoreBase = obShore;
            obShoreBase.impacts.craters.clear();
            obShore.impacts.craters = {obDeep};
            const auto bCtx = planet::planetTerrainContext(obShoreBase);
            const auto tCtx = planet::planetTerrainContext(obShore);
            double shoreDelta = 0.0;
            bool shoreInv = false;
            const double hs = obDeep.ejectaRadiusM * 1.02;
            const double st = (2.0 * hs) / 64.0;
            for (int iy = 0; iy < 64; ++iy) {
                for (int ix = 0; ix < 64; ++ix) {
                    const geometry::Vec3 p = dirXY(-hs + (double(ix) + 0.5) * st, -hs + (double(iy) + 0.5) * st);
                    const double d0 = std::max(0.0, obShore.ocean.seaLevel - terrain::sampleTerrain(bCtx, p).ground);
                    const double d1 = std::max(0.0, obShore.ocean.seaLevel - terrain::sampleTerrain(tCtx, p).ground);
                    if ((d0 > 0.0) != (d1 > 0.0)) shoreInv = true;
                    shoreDelta += std::abs(d1 - d0);
                }
            }
            require(!shoreInv && shoreDelta == 0.0,
                    "shoreline-crossing oblique crater preserves exact water ledger without inversion");

            // 11b-cache. #59 R2 P2: Streaming 32x32 (1024-point) chunk cross-section over an active
            //            submerged crater hits the thread-local guard cache, invalidates immediately on
            //            in-place state mutation, and is race-free & bit-exact across worker threads.
            std::fill(seaWorld.topography.elevation.begin(), seaWorld.topography.elevation.end(), -500.0f);
            seaWorld.ocean.seaLevel = 0.0;
            seaWorld.impacts.craters = {obDeep};
            const auto cacheCtx = planet::planetTerrainContext(seaWorld);

            std::vector<geometry::Vec3> insidePts;
            std::vector<geometry::Vec3> outsidePts;
            insidePts.reserve(1024);
            outsidePts.reserve(1024);
            for (int iz = 0; iz < 32; ++iz) {
                for (int ix = 0; ix < 32; ++ix) {
                    const double lx = (double(ix) - 15.5) * 40.0;
                    const double lz = (double(iz) - 15.5) * 40.0;
                    insidePts.push_back(dirXY(lx, lz));
                    outsidePts.push_back(dirXY(lx + 40'000.0, lz));
                }
            }
            auto medianChunkMs = [&](const std::vector<geometry::Vec3>& pts, double& sinkOut) {
                std::array<double, 9> samples{};
                // Warm cache once before timing steady-state streaming chunks.
                int32_t warmHint = -1;
                for (const auto& p : pts) sinkOut += terrain::sampleTerrain(cacheCtx, p, &warmHint).ground;
                for (double& ms : samples) {
                    int32_t hint = -1;
                    double acc = 0.0;
                    const auto t0 = std::chrono::steady_clock::now();
                    for (const auto& p : pts) acc += terrain::sampleTerrain(cacheCtx, p, &hint).ground;
                    const auto t1 = std::chrono::steady_clock::now();
                    sinkOut += acc;
                    ms = std::chrono::duration<double, std::milli>(t1 - t0).count();
                }
                std::sort(samples.begin(), samples.end());
                return samples[samples.size() / 2];
            };
            double benchSink = 0.0;
            const double outsideMs = medianChunkMs(outsidePts, benchSink);
            const double insideMs = medianChunkMs(insidePts, benchSink);
            std::cout << "  [Benchmark #59 R2] 1024-pt chunk outside=" << outsideMs
                      << "ms inside=" << insideMs << "ms obliqueErr160=" << (obErr160 * 1e-6)
                      << "Mm3 obliqueErr320=" << (obErr320 * 1e-6)
                      << "Mm3 verticalErr160=" << (vtErr160 * 1e-6) << "Mm3\n";
            require(benchSink != 0.0 && insideMs < std::max(1.5, outsideMs * 3.5),
                    "cached 1024-point streaming chunk inside active crater stays near outside-crater baseline");

            // In-place cache invalidation checks on seaLevel, elevation, freshness, and excavatedOnGrid.
            const geometry::Vec3 rimPt = dirXY(obDeep.radiusM * std::sqrt(obDeep.ellipticity), 0.0);
            const double zDeepRim = terrain::sampleTerrain(cacheCtx, rimPt).ground;
            require(zDeepRim > -500.0 + 40.0, "deep submerged oblique rim preserves full positive relief");

            seaWorld.ocean.seaLevel = -490.0; // forces clamping to <= -490 m
            const double zSeaDropRim = terrain::sampleTerrain(planet::planetTerrainContext(seaWorld), rimPt).ground;
            require(zSeaDropRim <= -490.0 + 1e-6 && zSeaDropRim < zDeepRim - 20.0,
                    "in-place seaLevel change immediately invalidates impact guard cache");

            seaWorld.ocean.seaLevel = 0.0;
            std::fill(seaWorld.topography.elevation.begin(), seaWorld.topography.elevation.end(), -10.0f);
            const double zShallowRim = terrain::sampleTerrain(planet::planetTerrainContext(seaWorld), rimPt).ground;
            require(zShallowRim <= 1e-6 && zShallowRim > -10.0,
                    "in-place elevation change immediately invalidates impact guard cache");

            std::fill(seaWorld.topography.elevation.begin(), seaWorld.topography.elevation.end(), -500.0f);
            const double zFresh1 = terrain::sampleTerrain(planet::planetTerrainContext(seaWorld), dirXY(0.0, 0.0)).ground;
            seaWorld.impacts.craters[0].freshness = 0.5;
            const double zFreshHalf = terrain::sampleTerrain(planet::planetTerrainContext(seaWorld), dirXY(0.0, 0.0)).ground;
            require(std::abs((zFreshHalf + 500.0) - 0.5 * (zFresh1 + 500.0)) < 1e-6,
                    "in-place crater freshness mutation immediately invalidates impact guard cache");

            // Worker-thread concurrency: 4 threads sampling the same 1024-point chunk are bit-exact.
            seaWorld.impacts.craters[0].freshness = 1.0;
            const auto mtCtx = planet::planetTerrainContext(seaWorld);
            std::vector<double> refGround(insidePts.size());
            for (size_t k = 0; k < insidePts.size(); ++k)
                refGround[k] = terrain::sampleTerrain(mtCtx, insidePts[k]).ground;
            std::array<std::vector<double>, 4> workerGround;
            std::array<std::thread, 4> threads;
            for (size_t t = 0; t < threads.size(); ++t) {
                workerGround[t].resize(insidePts.size());
                threads[t] = std::thread([&, t]() {
                    int32_t hint = -1;
                    for (size_t k = 0; k < insidePts.size(); ++k)
                        workerGround[t][k] = terrain::sampleTerrain(mtCtx, insidePts[k], &hint).ground;
                });
            }
            for (auto& th : threads) th.join();
            for (size_t t = 0; t < threads.size(); ++t)
                require(workerGround[t] == refGround,
                        "concurrent worker threads produce bit-exact cached crater relief");
        }

        // 11c. Exact analytical vs finite-difference terrace slope derivative across rho in [0.65, 1.0].
        for (bool isExc : {false, true}) {
            impacts::ImpactCrater terr = complex;
            terr.excavatedOnGrid = isExc;
            const double epsM = 1.0;
            for (double rho : {0.68, 0.72, 0.76, 0.82, 0.88, 0.94, 0.97}) {
                const double r = rho * terr.radiusM;
                const impacts::ImpactRelief mid = impacts::evaluateImpactRelief({terr}, dirAtDist(r), 0.0);
                const double hPlus = impacts::evaluateImpactRelief({terr}, dirAtDist(r + epsM), 0.0).offset;
                const double hMinus = impacts::evaluateImpactRelief({terr}, dirAtDist(r - epsM), 0.0).offset;
                const double fdSlope = (hPlus - hMinus) / (2.0 * epsM);
                const geometry::Vec3 u = dirAtDist(r);
                const geometry::Vec3 radialTan = normalized(geometry::Vec3{std::cos(r / geometry::PlanetRadius), 0.0, -std::sin(r / geometry::PlanetRadius)});
                const double anaSlope = dot(mid.grad - u * dot(mid.grad, u), radialTan);
                const double scale = std::max(1.0e-3, std::abs(fdSlope));
                require(std::abs(anaSlope - fdSlope) < 2.0e-4 * scale,
                        "complex crater terrace analytical slope matches finite-difference profile derivative");
            }
        }
    }

    // 12. #59 Item 3: Molten-surface giant impacts deposit heat + EventLedger record (Marchi et al. 2014),
    //     crater freshness is batch-invariant, and 2-hour init cadence drops zero dust events.
    {
        // 12a. Fully molten surface (magmaShare = 1, lid = 0) hit by 300 km impactor (E ~ 8.48e27 J).
        planet::Planet molten = unexcavatedPlanet;
        molten.impacts.craters.clear();
        molten.events.events.clear();
        molten.ocean.surfaceWater = 0.0;
        molten.state.mantlePotentialKelvin = 2800.0;
        molten.climate.surfaceKelvin = 2200.0;
        std::fill(molten.crust.magmaShare.begin(), molten.crust.magmaShare.end(), 1.0f);
        std::fill(molten.lid.solidLid.begin(), molten.lid.solidLid.end(), 0.0f);
        const double hBefore = mantle::mantleEnthalpyJm2(molten.state.mantlePotentialKelvin);
        const double tpBefore = molten.state.mantlePotentialKelvin;
        const impacts::PrimordialImpactor giantMolten{
            .id = 0x3004A7E0ULL, .arrivalYears = molten.time + 1.0e5,
            .direction = molten.grid->centre[0], .downrange = {0.0, 1.0, 0.0},
            .diameterM = 300'000.0, .velocityKmS = 20.0, .angleDeg = 45.0, .kind = impacts::ImpactorKind::Stony
        };
        molten.impacts.impactors = std::make_shared<const std::vector<impacts::PrimordialImpactor>>(std::vector{giantMolten});
        std::vector<impacts::ImpactShock> shocks;
        [&]() { auto _c = planet::planetImpactContext(molten); return impacts::stepPlanetaryImpacts(_c, molten.time, molten.time + 2.0e5, nullptr, &shocks); }();
        for (const auto& shock : shocks) molten.events.record(shock);
        const double hAfter = mantle::mantleEnthalpyJm2(molten.state.mantlePotentialKelvin);
        const double expectedMass = (std::numbers::pi / 6.0) * 3000.0 * std::pow(300'000.0, 3.0);
        const double expectedE = 0.5 * expectedMass * 20'000.0 * 20'000.0;
        const double sphereArea = 4.0 * std::numbers::pi * geometry::PlanetRadius * geometry::PlanetRadius;
        const double expectedDH = 0.30 * expectedE / sphereArea;
        const auto* recordedShock = molten.events.events.size() == 1
            ? std::get_if<impacts::ImpactShock>(&molten.events.events.front().payload)
            : nullptr;
        require(molten.state.mantlePotentialKelvin > tpBefore
                    && std::abs((hAfter - hBefore) - expectedDH) < 0.02 * expectedDH
                    && recordedShock != nullptr
                    && recordedShock->kineticEnergyJ > 8.0e27,
                "300 km impactor on fully molten surface deposits conserved kinetic heat and records EventLedger entry");

        // 12b. Step-batching invariance of crater freshness: [t0, t0+4Myr] == [t0, t0+1Myr] + [t0+1Myr, t0+4Myr].
        planet::Planet batched = unexcavatedPlanet;
        batched.impacts.craters.clear();
        std::fill(batched.crust.magmaShare.begin(), batched.crust.magmaShare.end(), 0.25f);
        std::fill(batched.lid.solidLid.begin(), batched.lid.solidLid.end(), 15'000.0f);
        std::fill(batched.lid.velocity.begin(), batched.lid.velocity.end(), geometry::Vec3{});
        const double t0 = batched.time;
        const impacts::PrimordialImpactor testBody{
            .id = 0xBA7C4101ULL, .arrivalYears = t0 + 1.0e6,
            .direction = batched.grid->centre[0], .downrange = {0.0, 1.0, 0.0},
            .diameterM = 5'000.0, .velocityKmS = 20.0, .angleDeg = 45.0, .kind = impacts::ImpactorKind::Stony
        };
        batched.impacts.impactors = std::make_shared<const std::vector<impacts::PrimordialImpactor>>(std::vector{testBody});
        planet::Planet splitAtImpact = batched;
        planet::Planet splitMid = batched;
        [&]() { auto _c = planet::planetImpactContext(batched); return impacts::stepPlanetaryImpacts(_c, t0, t0 + 4.0e6); }();
        [&]() { auto _c = planet::planetImpactContext(splitAtImpact); return impacts::stepPlanetaryImpacts(_c, t0, t0 + 1.0e6); }();
        [&]() { auto _c = planet::planetImpactContext(splitAtImpact); return impacts::stepPlanetaryImpacts(_c, t0 + 1.0e6, t0 + 4.0e6); }();
        [&]() { auto _c = planet::planetImpactContext(splitMid); return impacts::stepPlanetaryImpacts(_c, t0, t0 + 2.5e6); }();
        [&]() { auto _c = planet::planetImpactContext(splitMid); return impacts::stepPlanetaryImpacts(_c, t0 + 2.5e6, t0 + 4.0e6); }();
        require(batched.impacts.craters.size() == 1 && splitAtImpact.impacts.craters.size() == 1 && splitMid.impacts.craters.size() == 1
                    && batched.impacts.craters[0].freshness < 0.99
                    && std::abs(batched.impacts.craters[0].freshness - splitAtImpact.impacts.craters[0].freshness) < 1e-12
                    && std::abs(batched.impacts.craters[0].freshness - splitMid.impacts.craters[0].freshness) < 1e-12,
                "crater freshness is strictly invariant to step batching");

        // 12b-moving. Moving crater crossing a sharp rate boundary (cold dry thick lid -> melt = 0.8)
        //             over 2 Myr agrees across 1x2 Myr batch, 2x1 Myr split, 40x0.05 Myr fine steps,
        //             and an irregular 0.73 + 1.27 Myr split within < 1e-3 freshness and < 1e-4 rad position.
        {
            planet::Planet moving = unexcavatedPlanet;
            moving.impacts.impactors.reset();
            moving.tectonics.slabBasalt.clear();
            moving.ocean.surfaceWater = 0.0;
            std::fill(moving.crust.magmaShare.begin(), moving.crust.magmaShare.end(), 0.0f);
            std::fill(moving.lid.solidLid.begin(), moving.lid.solidLid.end(), 60'000.0f);
            std::fill(moving.lid.strainRate.begin(), moving.lid.strainRate.end(), 0.0f);
            std::fill(moving.hydrology.riverDischarge.begin(), moving.hydrology.riverDischarge.end(), 0.0f);

            const size_t cellA = 0;
            const size_t cellB = size_t(moving.grid->neighbors[cellA][0]);
            moving.crust.magmaShare[cellB] = 0.8f;

            const geometry::Vec3 pA = moving.grid->centre[cellA];
            const geometry::Vec3 pB = moving.grid->centre[cellB];
            const double arcAB = std::acos(std::clamp(dot(pA, pB), -1.0, 1.0));
            const geometry::Vec3 rotAxis = normalized(cross(pA, pB));
            const double intervalYr = 2.0 * chronology::Myr;
            const double omegaRadPerYr = arcAB / intervalYr;
            for (size_t i = 0; i < moving.grid->cells; ++i) {
                moving.lid.velocity[i] = cross(rotAxis, moving.grid->centre[i]) * (omegaRadPerYr * geometry::PlanetRadius);
            }

            impacts::ImpactCrater drifter{};
            drifter.id = 0x5900D001ULL;
            drifter.unitDir = pA;
            drifter.impactDirTangent = normalized(cross(rotAxis, pA));
            drifter.formedAtYears = t0 - 1.0e5;
            drifter.radiusM = 5000.0;
            drifter.depthM = 600.0;
            drifter.rimHeightM = 150.0;
            drifter.ejectaRadiusM = 15500.0;
            drifter.cosReach = std::cos(drifter.ejectaRadiusM / geometry::PlanetRadius);
            drifter.freshness = 1.0;
            moving.impacts.craters = {drifter};

            planet::Planet batch2M = moving;
            planet::Planet split2x1M = moving;
            planet::Planet fine40 = moving;
            planet::Planet irregular = moving;

            [&]() { auto _c = planet::planetImpactContext(batch2M); return impacts::stepPlanetaryImpacts(_c, t0, t0 + intervalYr); }();
            [&]() { auto _c = planet::planetImpactContext(split2x1M); return impacts::stepPlanetaryImpacts(_c, t0, t0 + 0.5 * intervalYr); }();
            [&]() { auto _c = planet::planetImpactContext(split2x1M); return impacts::stepPlanetaryImpacts(_c, t0 + 0.5 * intervalYr, t0 + intervalYr); }();
            for (int k = 0; k < 40; ++k) {
                const double a = t0 + double(k) * (intervalYr / 40.0);
                const double b = t0 + double(k + 1) * (intervalYr / 40.0);
                auto _c = planet::planetImpactContext(fine40);
                impacts::stepPlanetaryImpacts(_c, a, b);
            }
            const double tIrreg = t0 + 0.73 * chronology::Myr;
            [&]() { auto _c = planet::planetImpactContext(irregular); return impacts::stepPlanetaryImpacts(_c, t0, tIrreg); }();
            [&]() { auto _c = planet::planetImpactContext(irregular); return impacts::stepPlanetaryImpacts(_c, tIrreg, t0 + intervalYr); }();

            require(batch2M.impacts.craters.size() == 1 && split2x1M.impacts.craters.size() == 1
                        && fine40.impacts.craters.size() == 1 && irregular.impacts.craters.size() == 1,
                    "moving crater survives 2 Myr crossing into melt=0.8 cell");
            const auto& cBatch = batch2M.impacts.craters[0];
            const auto& cSplit = split2x1M.impacts.craters[0];
            const auto& cFine = fine40.impacts.craters[0];
            const auto& cIrreg = irregular.impacts.craters[0];

            const int endCell = grid::locateCell(*batch2M.grid, cBatch.unitDir);
            const double expectedHalf = std::exp(-(intervalYr / (2.5e9 * 5.0) + (0.5 * intervalYr) * (0.8 * 0.8 / (8.0 * chronology::Myr))));
            const double angSplit = std::acos(std::clamp(dot(cBatch.unitDir, cSplit.unitDir), -1.0, 1.0));
            const double angFine = std::acos(std::clamp(dot(cBatch.unitDir, cFine.unitDir), -1.0, 1.0));
            const double angIrreg = std::acos(std::clamp(dot(cBatch.unitDir, cIrreg.unitDir), -1.0, 1.0));
            require(size_t(endCell) == cellB
                        && std::abs(cBatch.freshness - expectedHalf) < 2e-3
                        && std::abs(cBatch.freshness - cSplit.freshness) < 1e-3 * cFine.freshness
                        && std::abs(cBatch.freshness - cFine.freshness) < 1e-3 * cFine.freshness
                        && std::abs(cBatch.freshness - cIrreg.freshness) < 1e-3 * cFine.freshness
                        && angSplit < 1e-4 && angFine < 1e-4 && angIrreg < 1e-4,
                    "moving crater crossing sharp melt boundary preserves batch-invariant freshness and position");
        }

        // 12c. Window-integrated dust injection drops ZERO events across 2-hour init cadence and
        //      conserves total injected dust identically between 2-hour and 15-minute steps.
        planet::Planet hadeanDust = unexcavatedPlanet;
        hadeanDust.time = 0.1e9;
        const double tWin0 = 86400.0 * 172.0;
        const double tWinEnd = tWin0 + 36.0 * 7200.0; // 3-day init window
        const auto allWindowEv = impacts::impactEventsInWindow(planet::planetImpactView(hadeanDust), tWin0, tWinEnd);
        std::vector<uint64_t> fullIds;
        for (const auto& ev : allWindowEv) fullIds.push_back(ev.id);
        std::sort(fullIds.begin(), fullIds.end());
        fullIds.erase(std::unique(fullIds.begin(), fullIds.end()), fullIds.end());

        std::vector<uint64_t> step2hIds;
        for (int s = 0; s < 36; ++s) {
            const double a = tWin0 + double(s) * 7200.0;
            for (const auto& ev : impacts::impactEventsInWindow(planet::planetImpactView(hadeanDust), a, a + 7200.0))
                step2hIds.push_back(ev.id);
        }
        std::sort(step2hIds.begin(), step2hIds.end());
        step2hIds.erase(std::unique(step2hIds.begin(), step2hIds.end()), step2hIds.end());
        require(!fullIds.empty() && step2hIds == fullIds,
                "2-hour atmosphere init cadence captures 100% of dust events in the 3-day control window");

        weather::SpectralAir air2h = weather::makeSpectralAir(planet::planetSpectralAirContext(drySurface), 16);
        std::fill(air2h.dust.begin(), air2h.dust.end(), 0.0);
        weather::SpectralAir air15m = air2h;
        for (int s = 0; s < 12; ++s)
            impacts::injectImpactEjectaDustForWindow(air2h, planet::planetImpactView(hadeanDust), tWin0 + double(s) * 7200.0, 7200.0);
        for (int s = 0; s < 96; ++s)
            impacts::injectImpactEjectaDustForWindow(air15m, planet::planetImpactView(hadeanDust), tWin0 + double(s) * 900.0, 900.0);
        double dust2hSum = 0.0, dust15mSum = 0.0;
        for (size_t i = 0; i < air2h.dust.size(); ++i) {
            dust2hSum += air2h.dust[i];
            dust15mSum += air15m.dust[i];
        }
        require(dust2hSum > 0.0 && std::abs(dust2hSum - dust15mSum) <= 1e-11 * std::max(1.0, dust15mSum),
                "window-integrated dust injection conserves total aerosol mass identically across 2h vs 15m steps");
    }

    // 13. #57-3: Explicit CHILI radiative benchmark option enforces fixed Bond albedo (0.10 vs 0.30) and clouds=OFF.
    {
        radiation::HeatContext ctx = planetHeatContext(drySurface);
        const radiation::DryGasColumn dry{.carbonWeightPa = 1.96e7, .oxygenWeightPa = 0.0};
        ctx.benchmark = {.fixedBondAlbedo = 0.10, .disableClouds = true};
        const radiation::PlanetClouds cl010 = radiation::preparePlanetClouds(ctx, dry, 1.0e4, 1500.0, 238.0, 100.0, true);
        require(cl010.stock.massKgM2() == 0.0, "CHILI benchmark option disables cloud deck formation");
        const radiation::PlanetRadiativeState rad010 = radiation::evaluatePlanetRadiation(ctx, cl010, dry, 1.0e4, 0.0, 1500.0, 238.0, true);
        ctx.benchmark = {.fixedBondAlbedo = 0.30, .disableClouds = true};
        const radiation::PlanetClouds cl030 = radiation::preparePlanetClouds(ctx, dry, 1.0e4, 1500.0, 238.0, 100.0, true);
        const radiation::PlanetRadiativeState rad030 = radiation::evaluatePlanetRadiation(ctx, cl030, dry, 1.0e4, 0.0, 1500.0, 238.0, true);
        require(std::abs(rad010.bondAlbedo - 0.10) < 1e-12 && std::abs(rad030.bondAlbedo - 0.30) < 1e-12
                    && rad010.cloudLongwaveWm2 == 0.0 && rad030.cloudLongwaveWm2 == 0.0
                    && rad010.absorbedWm2 > rad030.absorbedWm2 + 40.0,
                "CHILI radiative benchmark option strictly respects 0.10 vs 0.30 Bond albedo with clouds disabled");
    }

    std::cout << "PASS [Impacts] chelyabinsk=" << chelyabinsk.airburstAltM * 0.001
              << "km barringerD=" << barringer.finalDiameterM
              << "m chicxulubD=" << chicxulub.finalDiameterM * 0.001
              << "km obliqueEll=" << obliqueIron.ellipticity
              << " impactCoolK=" << (dustyS.temperature - cleanS.temperature)
              << " preserved and resolved crater transfer OK\n";
}
