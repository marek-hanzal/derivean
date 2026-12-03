// Impact scaling, material transfer and live-effects checks share controlled strikes (559 lines).
#include "mantle/fn/SilicateThermal.hpp"
#include "radiation/type/HeatContext.hpp"
#include "sphere/fn/Impacts.hpp"
#include "sphere/fn/ImpactTransport.hpp"
#include "sphere/fn/PlanetWater.hpp"
#include "radiation/fn/PlanetClouds.hpp"
#include "sphere/fn/PlanetHeat.hpp"
#include "sphere/fn/SpectralAir.hpp"
#include "sphere/fn/SphereCrustWater.hpp"
#include "sphere/fn/SpherePlanet.hpp"
#include "sphere/fn/SphereQuery.hpp"
#include "sphere/fn/SphereSurface.hpp"
#include "sphere/fn/SphereTectonics.hpp"
#include "astronomy/fn/DeepTime.hpp"
#include "astronomy/fn/Sky.hpp"
#include "geometry/constant/Sphere.hpp"
#include "chronology/constant/Timeline.hpp"
#include "physics/constant/Earth.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <iostream>
#include <numbers>
#include <numeric>

using namespace derivean;
using namespace derivean::sim;

namespace {

void require(bool ok, const char* msg) {
    if (ok) return;
    std::fprintf(stderr, "Impacts test FAILED: %s\n", msg);
    std::exit(1);
}

} // namespace

void testImpacts() {
    // 1. Real-world benchmark verification: Chelyabinsk, Tunguska, Barringer (Meteor Crater), Chicxulub.
    const CraterScaling chelyabinsk = computeImpactScaling(20.0, 19.0, 20.0, ImpactorKind::Stony);
    require(chelyabinsk.airburst && chelyabinsk.airburstAltM > 15000.0 && chelyabinsk.airburstAltM < 42000.0
                && chelyabinsk.finalDiameterM == 0.0 && chelyabinsk.tntKilotons > 200.0 && chelyabinsk.tntKilotons < 1200.0,
            "20 m stony bolide produces Chelyabinsk-class high-altitude airburst (~25-30 km, ~500 kt)");

    const CraterScaling tunguska = computeImpactScaling(55.0, 17.0, 35.0, ImpactorKind::Stony);
    require(tunguska.airburst && tunguska.airburstAltM > 3000.0 && tunguska.airburstAltM < 20000.0
                && tunguska.finalDiameterM == 0.0 && tunguska.tntKilotons > 3000.0,
            "55 m stony bolide produces Tunguska-class lower-atmosphere airburst (~8-12 km, multi-Mt)");

    const CraterScaling barringer = computeImpactScaling(50.0, 17.0, 45.0, ImpactorKind::Iron);
    require(!barringer.airburst && barringer.finalDiameterM > 1000.0 && barringer.finalDiameterM < 2400.0
                && barringer.centralPeakM == 0.0 && barringer.rimHeightM > 30.0,
            "50 m iron meteoroid survives atmosphere and forms Barringer-scale simple bowl crater");

    const CraterScaling chicxulub = computeImpactScaling(10000.0, 20.0, 45.0, ImpactorKind::Stony);
    require(!chicxulub.airburst && chicxulub.finalDiameterM > 80000.0 && chicxulub.finalDiameterM < 220000.0
                && chicxulub.peakRingM > 100.0 && chicxulub.meltThicknessM > 100.0,
            "10 km asteroid forms Chicxulub-scale multi-ring peak-ring basin with thick impact melt sheet");

    // The same body strikes dry rock in thin air, bursts in a dense column,
    // and deposits part of its energy in water before reaching a submerged bed.
    const auto denseAir = computeImpactScaling(50.0, 17.0, 45.0, ImpactorKind::Iron, {.airDensityKgM3 = 100.0});
    const auto dryRock = computeImpactScaling(500.0, 20.0, 45.0, ImpactorKind::Stony);
    const auto shallowSea = computeImpactScaling(500.0, 20.0, 45.0, ImpactorKind::Stony, {.waterDepthM = 400.0});
    const auto deepSea = computeImpactScaling(500.0, 20.0, 45.0, ImpactorKind::Stony, {.waterDepthM = 9000.0});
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
    const double fluxEarly = planetaryImpactFlux(0.15e9);
    const double fluxLhb = planetaryImpactFlux(0.65e9);
    const double fluxNow = planetaryImpactFlux(4.6e9);
    require(fluxEarly > fluxLhb && fluxLhb > fluxNow * 50.0 && fluxNow >= 1.0 && fluxNow < 1.1,
            "deep-time planetary impact flux peaks in Hadean/LHB and settles to ~1.0x at 4.6 Gyr");

    // 3. Conservative finite-volume crustal excavation on IcoGrid preserves exact felsic & basalt ledgers.
    // Verify 4.6 Gyr deep-time crater retention on L2 and use a fast 200 Myr L4 evolved globe for spatial L4 checks.
    const SpherePlanet ancient = evolveSpherePlanet(42, 4.6e9, 2);
    require(!ancient.craters.empty(), "evolved 4.6 Gyr planet preserves deep-time impact craters");
    SpherePlanet planet = evolveSpherePlanet(42, 200.0e6, 4);
    require(!planet.craters.empty(), "evolved L4 planet preserves deep-time impact craters");
    SpherePlanet impactColumn = planet;
    impactColumn.surfaceWater = 1.0;
    impactColumn.elevation[0] = -1000.0f;
    impactColumn.seaLevel = -2000.0;
    impactColumn.marinePoolLevel.resize(impactColumn.elevation.size(), DryWaterLevel);
    impactColumn.freshwaterLevel.resize(impactColumn.elevation.size(), DryWaterLevel);
    impactColumn.marinePoolLevel[0] = double(DryWaterLevel);
    impactColumn.freshwaterLevel[0] = 250.0f;
    impactColumn.weatherDatumM = 250.0;
    impactColumn.state.surfacePressurePa = 2.0e5;
    const auto column = sphereImpactEnvironment(impactColumn, 0);
    require(column.waterDepthM == 1250.0 &&
                std::abs(column.airDensityKgM3 * column.scaleHeightM * physics::Gravity - 2.0e5) < 1e-10,
            "impact samples atmosphere and depth at the local lake interface");

    auto sumReservoirs = [&](const SpherePlanet& p) -> std::pair<double, double> {
        double fTot = p.ledger.interiorFelsic;
        double bTot = p.ledger.interiorBasalt;
        for (size_t i = 0; i < p.felsic.size(); ++i) {
            fTot += p.felsic[i] + p.sediment[i];
            bTot += p.basalt[i] + (i < p.basaltSediment.size() ? p.basaltSediment[i] : 0.0);
        }
        return {fTot, bTot};
    };

    // Inject a synthetic fresh 640 km LHB basin centered on cell 0 (spans L4 ~480 km cell spacing)
    // and confirm exact zero-sum excavation from cavity onto neighbor ejecta collar cells.
    const auto [fBefore, bBefore] = sumReservoirs(planet);
    const double cav0Before = planet.felsic[0] + planet.sediment[0] + planet.basalt[0]
                            + (planet.basaltSediment.empty() ? 0.0 : planet.basaltSediment[0]);
    ImpactCrater synthetic{};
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
    SpherePlanet layered = planet;
    layered.craters = {synthetic};
    const double area0 = layered.grid->area[0];
    layered.magmaticCrust.resize(layered.elevation.size());
    layered.alteredCrust.resize(layered.elevation.size());
    layered.magmaticCrust[0].lava.volume = 0.0;
    layered.sediment[0] = layered.basaltSediment[0] = 0.0;
    layered.felsic[0] = 20'000.0 * area0;
    const double intactBasalt = layered.basalt[0];
    const double felsicCover = layered.felsic[0];
    const float intactAge = layered.crustAge[0];
    const float intactMantle = layered.mantleTemp[0];
    require(applyCratersToPlanet(layered) && layered.felsic[0] < felsicCover && layered.basalt[0] == intactBasalt
                && layered.crustAge[0] == intactAge && layered.mantleTemp[0] == intactMantle,
            "excavation removes the surface layer without cutting buried basalt or replacing its thermal and age history");
    const auto placed = layered.felsic;
    require(!applyCratersToPlanet(layered) && layered.felsic == placed, "one impact can only excavate once");

    SpherePlanet intruded = layered;
    intruded.craters = {synthetic};
    intruded.felsic[0] = 0.0;
    intruded.basalt[0] = 500.0 * area0;
    intruded.alteredCrust[0] = {.residue = 3000.0 * area0};
    intruded.magmaticCrust[0].intrusion.volume = 2000.0 * area0;
    require(applyCratersToPlanet(intruded) && intruded.basalt[0] == 0.0
                && intruded.magmaticCrust[0].intrusion.volume == 2000.0 * area0
                && intruded.alteredCrust[0].residue == 3000.0 * area0,
            "solid ejecta cannot pass through a molten intrusion to cut a deeper layer");

    // A low-scoring new arrival still alters rock before it falls out of the inspector catalogue.
    SpherePlanet crowded = layered;
    crowded.surfaceWater = 0.0;
    crowded.state.surfacePressurePa = 101325.0;
    std::fill(crowded.magmaShare.begin(), crowded.magmaShare.end(), 0.0f);
    std::fill(crowded.velocity.begin(), crowded.velocity.end(), geometry::Vec3{});
    ImpactCrater older = layered.craters.front();
    older.radiusM = 1.0e6;
    crowded.craters.assign(96, older);
    const PrimordialImpactor arrival{.id = 0xA771ULL, .arrivalYears = crowded.time + 1.0,
        .direction = synthetic.unitDir, .diameterM = 52'000.0, .velocityKmS = 25.0, .angleDeg = 90.0};
    crowded.impactors = std::make_shared<const std::vector<PrimordialImpactor>>(std::vector{arrival});
    require(stepPlanetaryImpacts(crowded, crowded.time, arrival.arrivalYears)
                && crowded.felsic[0] < placed[0] && crowded.craters.size() == 96
                && std::none_of(crowded.craters.begin(), crowded.craters.end(),
                    [&](const auto& crater) { return crater.id == arrival.id; }),
            "an arrival changes terrain before the preserved catalogue is limited");

    const SpherePlanet unexcavatedPlanet = planet;
    planet.craters.push_back(synthetic);
    const bool didExc = applyCratersToPlanet(planet);
    const auto [fAfter, bAfter] = sumReservoirs(planet);
    const double cav0After = planet.felsic[0] + planet.sediment[0] + planet.basalt[0]
                           + (planet.basaltSediment.empty() ? 0.0 : planet.basaltSediment[0]);
    require(didExc && planet.craters.back().excavatedOnGrid && cav0After < cav0Before,
            "fresh 640 km basin excavates cavity onto IcoGrid collar cells");
    require(std::abs(fAfter - fBefore) / std::max(1.0, fBefore) < 1e-13
                && std::abs(bAfter - bBefore) / std::max(1.0, bBefore) < 1e-13,
            "crater excavation & ejecta collar redeposition strictly conserve felsic and basalt mass");

    // 4. Continuous analytic crater relief: simple bowl & complex central peak + rim + ejecta decay.
    std::vector<ImpactCrater> simpleList;
    ImpactCrater simple{};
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
    const ImpactRelief sCenter = evaluateImpactRelief(simpleList, dirAtDist(0.0), 0.0);
    const ImpactRelief sRim = evaluateImpactRelief(simpleList, dirAtDist(600.0), 0.0);
    const ImpactRelief sEjecta = evaluateImpactRelief(simpleList, dirAtDist(950.0), 0.0);
    const ImpactRelief sEdgeIn = evaluateImpactRelief(simpleList, dirAtDist(simple.ejectaRadiusM * 0.995), 0.0);
    const ImpactRelief sFar = evaluateImpactRelief(simpleList, dirAtDist(2500.0), 0.0);
    require(sCenter.offset < -180.0 && sRim.offset > 15.0 && sEjecta.offset > 2.0
                && std::abs(sEdgeIn.offset) < 1e-3 && sFar.offset == 0.0,
            "simple bowl crater has deep cavity, raised rim, decaying ejecta, and continuous zero boundary at ejectaRadiusM");

    // Verify sub-grid crater without ejecta collar cells does NOT falsely mark excavatedOnGrid = true.
    SpherePlanet subGridPlanet = planet;
    subGridPlanet.craters.clear();
    ImpactCrater tinyBasin{};
    tinyBasin.id = 0x50B621D1ULL;
    tinyBasin.unitDir = {0.0, 1.0, 0.0};
    tinyBasin.formedAtYears = subGridPlanet.time - 1.0e6;
    tinyBasin.radiusM = 26000.0; // smaller than L4 (~500 km) spacing -> zero collar cells
    tinyBasin.depthM = 1200.0;
    tinyBasin.rimHeightM = 350.0;
    tinyBasin.ejectaRadiusM = 65000.0;
    tinyBasin.cosReach = std::cos(tinyBasin.ejectaRadiusM / geometry::PlanetRadius);
    tinyBasin.freshness = 1.0;
    tinyBasin.excavatedOnGrid = false;
    subGridPlanet.craters.push_back(tinyBasin);
    const bool subExc = applyCratersToPlanet(subGridPlanet);
    require(!subExc && !subGridPlanet.craters[0].excavatedOnGrid,
            "sub-grid crater with zero collar cells leaves the cell unchanged");

    // An impact marker is carried by the simulated velocity on the crust.
    SpherePlanet drift = planet;
    drift.impactors.reset();
    drift.craters = {tinyBasin};
    std::fill(drift.velocity.begin(), drift.velocity.end(), geometry::Vec3{0.03, 0.0, 0.0});
    stepPlanetaryImpacts(drift, drift.time, drift.time + 1.0e5);
    require(drift.craters.size() == 1 && drift.craters.front().unitDir.x > 0.0,
            "crater follows the velocity of its material");
    require(subGridPlanet.basalt == planet.basalt && subGridPlanet.sediment == planet.sediment,
            "an unresolved cavity cannot mutate a rock reservoir");

    std::vector<ImpactCrater> complexList;
    ImpactCrater complex{};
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
    const ImpactRelief cPeak = evaluateImpactRelief(complexList, dirAtDist(0.0), 0.0);
    const ImpactRelief cFloor = evaluateImpactRelief(complexList, dirAtDist(3200.0), 0.0);
    require(cPeak.offset > cFloor.offset + 200.0 && cFloor.meltSheet > 0.5,
            "complex crater produces central rebound peak rising above impact melt floor");

    // 5. Live bolide optical flash vs delayed acoustic shockwave arrival (Collins et al. 2005).
    ImpactEvent live{};
    live.id = 0xB011DE01ULL;
    live.unitDir = {0.0, 0.0, 1.0};
    live.entryDir = {0.0, 0.5, 0.866};
    live.startSeconds = 1000.0;
    live.durationSec = 2400.0;
    live.tntKilotons = 450.0;
    live.airburstAltM = 24000.0;
    const geometry::Vec3 obs30km = dirAtDist(30000.0);
    const double slantM = std::hypot(30000.0, 24000.0);
    const ImpactLocalEffect atFlash = impactEffectAt({live}, obs30km, 1000.8);
    const ImpactLocalEffect atBoom = impactEffectAt({live}, obs30km, 1000.0 + slantM / 340.0 + 0.4);
    require(atFlash.flashIntensity > 0.25 && atFlash.blastOverpressurePa == 0.0,
            "bolide flashes brightly at detonation before acoustic shockwave arrives");
    require(atBoom.flashIntensity == 0.0 && atBoom.blastOverpressurePa > 200.0 && atBoom.boomEventId == live.id,
            "delayed acoustic blast overpressure arrives at sound speed ~slant/340 s later");

    ImpactEvent valleyBurst = live;
    valleyBurst.surfaceAltitudeM = -5000.0;
    valleyBurst.airburstAltM = 4000.0;
    const auto lookDown = impactEffectAt({valleyBurst}, live.unitDir, 1000.8, {}, 1000.0);
    const auto hearBelow = impactEffectAt({valleyBurst}, live.unitDir, 1000.0 + 2000.0 / 340.0 + 0.4, {}, 1000.0);
    require(lookDown.flashIntensity > 0.25 && dot(lookDown.flashDirEcef, live.unitDir) < -0.99
                && lookDown.blastOverpressurePa == 0.0 && hearBelow.boomEventId == live.id,
            "an airburst above a deep basin uses source and observer altitudes for direction and sound");

    // Compare the same scar under solid and molten surroundings. Ongoing
    // bombardment and lithospheric recycling can change snapshot counts.
    SpherePlanet solid = drift;
    std::fill(solid.velocity.begin(), solid.velocity.end(), geometry::Vec3{});
    std::fill(solid.strainRate.begin(), solid.strainRate.end(), 0.0f);
    std::fill(solid.solidLid.begin(), solid.solidLid.end(), 60'000.0f);
    std::fill(solid.riverDischarge.begin(), solid.riverDischarge.end(), 0.0f);
    std::fill(solid.magmaShare.begin(), solid.magmaShare.end(), 0.0f);
    solid.tectonics.slabBasalt.clear();
    SpherePlanet relaxed = solid;
    std::fill(relaxed.magmaShare.begin(), relaxed.magmaShare.end(), 1.0f);
    stepPlanetaryImpacts(solid, drift.time, drift.time + 30.0e6);
    stepPlanetaryImpacts(relaxed, drift.time, drift.time + 30.0e6);
    require(relaxed.craters.empty() && !solid.craters.empty() && solid.craters.front().freshness < 1.0,
            "an existing scar fades and relaxes quickly on molten terrain");

    // 7. Oblique impact angle physics: ellipticity (theta < 15 deg), uprange gouge, butterfly ejecta & Poncelet stopping.
    const CraterScaling obliqueIron = computeImpactScaling(8.0, 3.0, 10.0, ImpactorKind::Iron);
    const CraterScaling steepIron = computeImpactScaling(8.0, 3.0, 60.0, ImpactorKind::Iron);
    require(!obliqueIron.airburst && obliqueIron.ellipticity > 1.35 && steepIron.ellipticity == 1.0,
            "shallow oblique impact (< 15 deg) elongates elliptically while steep 60 deg impact stays circular");
    require(obliqueIron.gougeLengthM > 0.0 && obliqueIron.penetrationDepthM > 0.0
                && obliqueIron.survivingMassKg > 0.5 * obliqueIron.impactorMassKg,
            "low-velocity oblique iron impactor carves a gouge and arrests most of its unvaporized mass");
    require(chicxulub.survivingMassKg < 0.02 * chicxulub.impactorMassKg && chicxulub.ejectaDustKg > 1.0e13,
            "hypervelocity Chicxulub strike vaporizes/melts impactor and injects > 1e13 kg fine ejecta dust");

    // Verify butterfly ejecta (crossrange & downrange > uprange forbidden zone) and Carslaw-Jaeger melt cooling.
    ImpactCrater obCrater{};
    obCrater.id = 0x0B11C001ULL;
    obCrater.unitDir = {0.0, 0.0, 1.0};
    obCrater.impactDirTangent = {1.0, 0.0, 0.0}; // flying toward +X (downrange = +X, uprange = -X, cross = +/-Y)
    obCrater.kind = ImpactorKind::Iron;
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
    const ImpactRelief ejDown = evaluateImpactRelief({obCrater}, dirXY(+9000.0, 0.0), 0.0, 4.6e9);
    const ImpactRelief ejSide = evaluateImpactRelief({obCrater}, dirXY(0.0, +7000.0), 0.0, 4.6e9);
    const ImpactRelief ejUp   = evaluateImpactRelief({obCrater}, dirXY(-9000.0, 0.0), 0.0, 4.6e9);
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
            double prev = evaluateImpactRelief({obCrater}, dirXY(dir < 2 ? sign * (axisLen * 0.80) : 0.0,
                                                                 dir == 2 ? (axisLen * 0.80) : 0.0), 0.0, 4.6e9).offset;
            for (int k = 1; k <= 60; ++k) {
                const double s = axisLen * (0.80 + 0.40 * (double(k) / 60.0));
                const double cur = evaluateImpactRelief({obCrater}, dirXY(dir < 2 ? sign * s : 0.0,
                                                                          dir == 2 ? s : 0.0), 0.0, 4.6e9).offset;
                maxRimStep = std::max(maxRimStep, std::abs(cur - prev));
                prev = cur;
            }
        }
        // Sweep crossrange outer flank through rho in [2.6, 3.6] to ensure zero cliff at cull boundary.
        double maxFlankStep = 0.0;
        double prevFlank = evaluateImpactRelief({obCrater}, dirXY(0.0, bSemi * 2.6), 0.0, 4.6e9).offset;
        for (int k = 1; k <= 40; ++k) {
            const double s = bSemi * (2.6 + 1.0 * (double(k) / 40.0));
            const double cur = evaluateImpactRelief({obCrater}, dirXY(0.0, s), 0.0, 4.6e9).offset;
            maxFlankStep = std::max(maxFlankStep, std::abs(cur - prevFlank));
            prevFlank = cur;
        }
        // Sweep across xPar = 0 inside uprange gouge region (y = 0, x from -100 m to +100 m around crossrange rim).
        const double gMinus = evaluateImpactRelief({obCrater}, dirXY(-5.0, bSemi * 1.05), 0.0, 4.6e9).offset;
        const double gPlus  = evaluateImpactRelief({obCrater}, dirXY(+5.0, bSemi * 1.05), 0.0, 4.6e9).offset;
        require(maxRimStep < 25.0 && maxFlankStep < 2.0 && std::abs(gPlus - gMinus) < 1.0,
                "oblique elliptical crater relief is C^0-continuous across rim, crossrange flank cull, and xPar=0 gouge");
    }

    // Verify exact Poncelet (1839) / Allen et al. (1957) stopping depth without any factor-of-2 error:
    // d = (m / (C_d rho_t A)) * ln(1 + C_d rho_t v^2 / (2 R_t)) at sub-hypervelocity v = 1 km/s.
    {
        const CraterScaling slowIron = computeImpactScaling(2.0, 1.0, 90.0, ImpactorKind::Iron, {.airDensityKgM3 = 0.0});
        const double area = std::numbers::pi * 1.0 * 1.0;
        const double exactPoncelet = (slowIron.impactorMassKg / (2700.0 * area))
                                   * std::log(1.0 + (2700.0 * 1000.0 * 1000.0) / (2.0 * 5.0e7));
        require(std::abs(slowIron.penetrationDepthM - exactPoncelet) < 1e-6,
                "Poncelet stopping depth matches exact analytical integral without factor-of-2 error");
    }

    const ImpactRelief hotFloor  = evaluateImpactRelief({obCrater}, dirXY(+1500.0, 0.0), 0.0, 4.6e9);
    const ImpactRelief coldFloor = evaluateImpactRelief({obCrater}, dirXY(+1500.0, 0.0), 0.0, 4.6e9 + 50.0e6);
    require(hotFloor.residualHeatK > 50.0 && coldFloor.residualHeatK < 1.0 && hotFloor.meteoriteCore > 0.1
                && hotFloor.meteoriteCoreKind == ImpactorKind::Iron,
            "fresh melt sheet radiates Carslaw-Jaeger residual heat that cools over Myr, and downrange floor exposes arrested core");

    // 8. Fireball thermal pulse, horizon occlusion, downwind dust advection, and Beer-Lambert radiative cooling.
    ImpactEvent dustStrike{};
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

    const ImpactLocalEffect nearTh = impactEffectAt({dustStrike}, dirXY(12000.0, 0.0), 2004.0, {0.0, 0.0, 0.0});
    const ImpactLocalEffect farTh  = impactEffectAt({dustStrike}, dirXY(700000.0, 0.0), 2004.0, {0.0, 0.0, 0.0});
    require(nearTh.thermalFluxWm2 > 100.0 && nearTh.thermalTempRiseK > 0.1 && farTh.thermalFluxWm2 == 0.0,
            "fireball heats nearby observers while Earth curvature occludes distant observers beyond horizon");

    // Observer at +12 km East vs -12 km West on equator under 20 m/s eastward ECEF wind ({0, +20, 0}) at t = +600 s.
    const geometry::Vec3 eqCenter{1.0, 0.0, 0.0};
    const double dAng = 12000.0 / geometry::PlanetRadius;
    const geometry::Vec3 eqEast = {std::cos(dAng), std::sin(dAng), 0.0};
    const geometry::Vec3 eqWest = {std::cos(dAng), -std::sin(dAng), 0.0};
    dustStrike.unitDir = eqCenter;
    dustStrike.ejectaDustKg = 5.0e8;
    const ImpactLocalEffect downWind = impactEffectAt({dustStrike}, eqEast, 2600.0, {0.0, 20.0, 0.0});
    const ImpactLocalEffect upWind   = impactEffectAt({dustStrike}, eqWest, 2600.0, {0.0, 20.0, 0.0});
    require(downWind.dustPlumeKgM3 > 1e-6 && downWind.dustPlumeKgM3 > upWind.dustPlumeKgM3 * 10.0,
            "impact ejecta dust puff advects downwind with local ECEF wind vector");

    // Global T16 SpectralAir ejecta dust injection cools sunlit impact column via Beer-Lambert attenuation.
    // Normalize the dry surface fixture to a 1-bar temperate atmosphere so radiative relaxation
    // timescale tau = c_p P / (4 g eps sigma T^3) reflects modern Earth rather than a multi-bar CO2 world.
    SpherePlanet drySurface = planet;
    drySurface.surfaceWater = 0.0;
    drySurface.surfaceKelvin = 288.0;
    drySurface.state.surfacePressurePa = 101325.0;
    drySurface.state.co2Bar = 0.0004;
    drySurface.state.bondAlbedo = 0.30;
    std::fill(drySurface.oceanWet.begin(), drySurface.oceanWet.end(), uint8_t{0});
    std::fill(drySurface.oceanMask.begin(), drySurface.oceanMask.end(), 0.0f);
    std::fill(drySurface.magmaShare.begin(), drySurface.magmaShare.end(), 0.0f);
    std::fill(drySurface.temperature.begin(), drySurface.temperature.end(), 288.0f);
    SpectralAir cleanAir = makeSpectralAir(drySurface, 16);
    SpectralAir dustyAir = cleanAir;
    dustStrike.ejectaDustKg = 5.0e14; // Chicxulub-scale aerosol cloud
    const astronomy::Instant noon{.epoch = astronomy::J2000, .seconds = 86400.0 * 172.0, .age = planet.time};
    // Place strike right on the sunlit subsolar point so Beer-Lambert shortwave dimming cools strongly.
    const geometry::Vec3 sunDir = normalized(astronomy::skyAt(noon).sun);
    dustStrike.unitDir = sunDir;
    injectImpactEjectaDust(dustyAir, drySurface, {dustStrike}, 14400.0);
    stepSpectralAir(cleanAir, drySurface, noon, 14400.0);
    stepSpectralAir(dustyAir, drySurface, noon, 14400.0);
    const AirSample cleanS = sampleSpectralAir(cleanAir, sunDir, 0.0);
    const AirSample dustyS = sampleSpectralAir(dustyAir, sunDir, 0.0);
    require(dustyS.dust > cleanS.dust * 50.0 && dustyS.temperature < cleanS.temperature - 0.15,
            "global impact ejecta dust injection increases atmospheric dust and radiatively cools sunlit air");

    // 9. W4-C3: Neukum-Ivanov Chicxulub rate (~1 per 100 Myr at 2..4.6 Gyr), no 26 km Hadean cap,
    //    and authoritative melt-sheet + lithospheric damage + ocean vaporization conservation.
    {
        const auto catalog = seedPrimordialImpactors(42);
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
        SpherePlanet basinTest = evolveSpherePlanet(42, 0.0, 4);
        basinTest.surfaceKelvin = 288.0;
        basinTest.state.surfaceThermalResponse = 0.0;
        basinTest.state.lithosphereM = 50'000.0;
        std::fill(basinTest.solidLid.begin(), basinTest.solidLid.end(), 50'000.0f);
        std::fill(basinTest.magmaShare.begin(), basinTest.magmaShare.end(), 0.0f);
        std::fill(basinTest.mantleTemp.begin(), basinTest.mantleTemp.end(), 0.0f);
        for (size_t i = 0; i < basinTest.felsic.size(); ++i) basinTest.felsic[i] = 20'000.0 * basinTest.grid->area[i];
        updateSphereElevation(basinTest);
        const double elevBefore = basinTest.elevation[0];
        basinTest.craters = {synthetic};
        require(applyCratersToPlanet(basinTest), "giant basin excavates onto L4 continental grid");
        updateSphereElevation(basinTest);
        require(elevBefore - basinTest.elevation[0] > 1400.0,
                "giant basin post-Airy depression retains physical multi-km relief");

        // Mach-stem airblast continuity across r1 == rm1 (Collins et al. 2005 Eqs. 55-57).
        ImpactEvent lowBurst{};
        lowBurst.id = 0xB1A57001ULL;
        lowBurst.unitDir = {0.0, 0.0, 1.0};
        lowBurst.startSeconds = 1000.0;
        lowBurst.durationSec = 2400.0;
        lowBurst.tntKilotons = 1000.0; // ktScale = 10
        lowBurst.airburstAltM = 2000.0; // zb1 = 200 < 550 -> rm1 = 550*200/(1.2*350) = 261.905 -> r_m = 2619 m
        const double rmMeters = ((550.0 * 200.0) / (1.2 * 350.0)) * 10.0;
        const double slantL = std::hypot(rmMeters - 5.0, lowBurst.airburstAltM);
        const double slantR = std::hypot(rmMeters + 5.0, lowBurst.airburstAltM);
        const double pL = impactEffectAt({lowBurst}, dirAtDist(rmMeters - 5.0), 1000.0 + slantL / 340.0 + 0.4).blastOverpressurePa;
        const double pR = impactEffectAt({lowBurst}, dirAtDist(rmMeters + 5.0), 1000.0 + slantR / 340.0 + 0.4).blastOverpressurePa;
        require(pL > 0.0 && pR > 0.0 && std::abs(pL - pR) / std::max(pL, pR) < 0.05,
                "airburst Mach-stem and regular-reflection overpressure join continuously at rm1");

        // Brown et al. (2002) present-day live bolide cadence (~30/yr, not 306/yr) and Hadean Poisson (>8/window).
        SpherePlanet liveModern = planet;
        liveModern.time = 4.6e9;
        std::vector<uint64_t> modernIds;
        for (int step = 0; step < 60 * 48; ++step) {
            for (const auto& ev : activeImpactEvents(liveModern, double(step) * 1800.0))
                modernIds.push_back(ev.id);
        }
        std::sort(modernIds.begin(), modernIds.end());
        modernIds.erase(std::unique(modernIds.begin(), modernIds.end()), modernIds.end());
        SpherePlanet liveHadean = planet;
        liveHadean.time = 0.1e9;
        std::vector<uint64_t> hadeanIds;
        for (int step = 0; step < 8; ++step) {
            for (const auto& ev : activeImpactEvents(liveHadean, double(step) * 1800.0))
                hadeanIds.push_back(ev.id);
        }
        std::sort(hadeanIds.begin(), hadeanIds.end());
        hadeanIds.erase(std::unique(hadeanIds.begin(), hadeanIds.end()), hadeanIds.end());
        require(modernIds.size() <= 18 && hadeanIds.size() > 8,
                "Brown et al. live bolides follow present-day cadence and un-truncated Hadean Poisson rates");

        SpherePlanet coupled = unexcavatedPlanet;
        coupled.craters.clear();
        if (coupled.basalt[0] + coupled.felsic[0] < 3000.0 * coupled.grid->area[0]) {
            const double addBasalt = 5000.0 * coupled.grid->area[0];
            coupled.basalt[0] += addBasalt;
            coupled.ledger.initialBasalt += addBasalt;
        }
        ImpactCrater giant = synthetic;
        giant.meltThicknessM = 600.0;
        giant.energyJoules = 3.0e23; // Chicxulub-class strike
        coupled.craters.push_back(giant);
        coupled.freshwaterCellM3.assign(coupled.grid->cells, 0.0);
        coupled.freshwaterVolume = 0.0;
        coupled.marineCellM3.assign(coupled.grid->cells, 500.0 * coupled.grid->area[0]);
        coupled.surfaceWater = std::accumulate(coupled.marineCellM3.begin(), coupled.marineCellM3.end(), 0.0);
        coupled.ledger.waterInventory = coupled.surfaceWater + coupled.ledger.dissolvedWater +
            coupled.ledger.trappedWater + coupled.ledger.boundWater + coupled.ledger.magmaticWater +
            coupled.ledger.slabWater + coupled.ledger.iceSheetWater + coupled.ledger.escapedWater;
        const double surfaceAndBoundBefore = coupled.surfaceWater + coupled.ledger.boundWater;
        const double vaporBefore = vaporWaterVolume(coupled);
        require(applyCratersToPlanet(coupled) &&
                    coupled.magmaticCrust[0].lava.volume + coupled.magmaticCrust[0].felsic.volume > 0.0 &&
                    coupled.tectonics.damage[0] >= 0.5f &&
                    vaporWaterVolume(coupled) > vaporBefore &&
                    coupled.surfaceWater + coupled.ledger.boundWater < surfaceAndBoundBefore &&
                    budgetError(coupled) < 1e-12 && waterBudgetError(coupled) < 1e-12,
                "major impact emplaces conserved melt sheet, damages lithosphere, and vaporizes ocean water");
        // Verify melt sheet enthalpy encodes molten solidus+superheat (>1200 K above surface, not 200 K).
        const auto& mc0 = coupled.magmaticCrust[0];
        if (mc0.lava.volume > 0.0) {
            const double jPerKg = mc0.lava.enthalpy / (mc0.lava.volume * 2950.0);
            require(jPerKg > 1.2e6, "impact basalt melt sheet carries surface-referenced solidus+superheat enthalpy");
        }
    }

    // 10. #53 P0: Giant impact ejecta collar bounds (R >= 1,440 km) strictly preserve lo <= hi
    //     and spread ejecta smoothly over a wide Housen collar instead of a narrow high-pileup ring.
    {
        const CraterScaling giantImpact = computeImpactScaling(340'000.0, 26.0, 60.0, ImpactorKind::Stony,
                                                               {.airDensityKgM3 = 0.0});
        const double giantR = 0.5 * giantImpact.finalDiameterM;
        const double giantASemi = giantR * std::sqrt(giantImpact.ellipticity);
        require(giantR >= 1'400'000.0 && giantImpact.ejectaRadiusM >= giantASemi * 3.0
                    && giantImpact.ejectaRadiusM <= std::numbers::pi * geometry::PlanetRadius,
                "giant basin-forming impact (R >= 1,400 km) keeps ejectaRadiusM >= 3*aSemi without inverted clamp UB");

        // Even an extreme planetary-scale synthetic input must stay strictly finite and <= pi * R_p.
        const CraterScaling extremeImpact = computeImpactScaling(4'000'000.0, 30.0, 10.0, ImpactorKind::Iron,
                                                                 {.airDensityKgM3 = 0.0});
        require(std::isfinite(extremeImpact.ejectaRadiusM)
                    && extremeImpact.ejectaRadiusM > 0.0
                    && extremeImpact.ejectaRadiusM <= std::numbers::pi * geometry::PlanetRadius,
                "planetary-scale impact ejecta reach stays strictly clamped to <= pi * PlanetRadius");

        SpherePlanet giantWorld = unexcavatedPlanet;
        giantWorld.craters.clear();
        for (size_t i = 0; i < giantWorld.felsic.size(); ++i) {
            giantWorld.felsic[i] = 20'000.0 * giantWorld.grid->area[i];
            giantWorld.sediment[i] = 0.0;
            giantWorld.basaltSediment[i] = 0.0;
        }
        ImpactCrater huge{};
        huge.id = 0x61A47B53ULL;
        huge.unitDir = giantWorld.grid->centre[0];
        huge.formedAtYears = giantWorld.time;
        huge.radiusM = 1'440'000.0;
        huge.depthM = 4'400.0;
        huge.rimHeightM = 2'600.0;
        huge.ejectaRadiusM = std::min(std::numbers::pi * geometry::PlanetRadius, huge.radiusM * 3.1);
        huge.cosReach = std::cos(std::min(std::numbers::pi, huge.ejectaRadiusM / geometry::PlanetRadius));
        huge.freshness = 1.0;
        giantWorld.craters.push_back(huge);
        const auto [fgBefore, bgBefore] = sumReservoirs(giantWorld);
        require(applyCratersToPlanet(giantWorld) && giantWorld.craters[0].excavatedOnGrid,
                "1,440 km radius giant basin excavates cleanly onto grid");
        int collarCells = 0;
        double maxDepositM = 0.0;
        for (size_t i = 0; i < giantWorld.sediment.size(); ++i) {
            const double depM = (giantWorld.sediment[i] + giantWorld.basaltSediment[i]) / giantWorld.grid->area[i];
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
        ImpactCrater resolved = synthetic;
        resolved.excavatedOnGrid = true;
        resolved.unitDir = {0.0, 0.0, 1.0};
        resolved.centralPeakM = 350.0;
        resolved.peakRingM = 620.0;
        const ImpactRelief resCenter = evaluateImpactRelief({resolved}, dirAtDist(0.0), 0.0);
        const ImpactRelief resCollar = evaluateImpactRelief({resolved}, dirAtDist(resolved.radiusM * 1.4), 0.0);
        require(resCenter.offset >= 0.0 && resCollar.offset == 0.0,
                "already-excavated L5 crater never double-excavates cavity or double-deposits collar");

        ImpactCrater resolvedFlat = resolved;
        resolvedFlat.centralPeakM = 0.0;
        resolvedFlat.peakRingM = 0.0;
        const ImpactRelief flatCenter = evaluateImpactRelief({resolvedFlat}, dirAtDist(0.0), 0.0);
        require(std::abs(flatCenter.offset) < 1e-12,
                "already-excavated basin without central peak has exact zero floor depression");

        // Verify zero net 2D area integral for both excavated and non-excavated craters.
        auto radialNetVolume = [&](const ImpactCrater& cr) {
            constexpr int N = 4000;
            const double rMax = cr.ejectaRadiusM;
            const double dr = rMax / double(N);
            double integral = 0.0;
            for (int k = 0; k < N; ++k) {
                const double r = (double(k) + 0.5) * dr;
                const double h = evaluateImpactRelief({cr}, dirAtDist(r), 0.0).offset;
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
        SpherePlanet seaWorld = unexcavatedPlanet;
        seaWorld.craters.clear();
        seaWorld.landform.reset();
        seaWorld.volcanicDeposits.reset();
        seaWorld.seaLevel = 0.0;
        seaWorld.surfaceWater = 1.0e18;
        std::fill(seaWorld.magmaShare.begin(), seaWorld.magmaShare.end(), 0.0f);
        std::fill(seaWorld.oceanWet.begin(), seaWorld.oceanWet.end(), uint8_t{1});
        std::fill(seaWorld.oceanMask.begin(), seaWorld.oceanMask.end(), 1.0f);
        std::fill(seaWorld.marinePoolLevel.begin(), seaWorld.marinePoolLevel.end(), DryWaterLevel);
        std::fill(seaWorld.freshwaterLevel.begin(), seaWorld.freshwaterLevel.end(), DryWaterLevel);
        for (double bedDepth : {-500.0, -15.0}) {
            std::fill(seaWorld.elevation.begin(), seaWorld.elevation.end(), float(bedDepth));
            ImpactCrater subCrater = simple;
            subCrater.unitDir = {0.0, 0.0, 1.0};
            subCrater.radiusM = 1200.0;
            subCrater.depthM = 250.0;
            subCrater.rimHeightM = 48.0;
            subCrater.ejectaRadiusM = subCrater.radiusM * 3.1;
            subCrater.cosReach = std::cos(subCrater.ejectaRadiusM / geometry::PlanetRadius);
            subCrater.excavatedOnGrid = false;
            seaWorld.craters = {subCrater};
            constexpr int N = 600;
            const double dr = subCrater.ejectaRadiusM / double(N);
            double waterBefore = 0.0, waterAfter = 0.0;
            for (int k = 0; k < N; ++k) {
                const double r = (double(k) + 0.5) * dr;
                const double ringArea = 2.0 * std::numbers::pi * r * dr;
                const auto col = sampleSphereTerrain(seaWorld, dirAtDist(r));
                waterBefore += std::max(0.0, seaWorld.seaLevel - bedDepth) * ringArea;
                waterAfter += std::max(0.0, seaWorld.seaLevel - col.ground) * ringArea;
            }
            const double cavRef = 0.5 * std::numbers::pi * subCrater.radiusM * subCrater.radiusM * subCrater.depthM;
            require(std::abs(waterAfter - waterBefore) < 2e-3 * cavRef,
                    "submarine 1.2 km crater creates zero off-ledger water volume at fixed sea level");
        }

        // 11c. Exact analytical vs finite-difference terrace slope derivative across rho in [0.65, 1.0].
        for (bool isExc : {false, true}) {
            ImpactCrater terr = complex;
            terr.excavatedOnGrid = isExc;
            const double epsM = 1.0;
            for (double rho : {0.68, 0.72, 0.76, 0.82, 0.88, 0.94, 0.97}) {
                const double r = rho * terr.radiusM;
                const ImpactRelief mid = evaluateImpactRelief({terr}, dirAtDist(r), 0.0);
                const double hPlus = evaluateImpactRelief({terr}, dirAtDist(r + epsM), 0.0).offset;
                const double hMinus = evaluateImpactRelief({terr}, dirAtDist(r - epsM), 0.0).offset;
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
        SpherePlanet molten = unexcavatedPlanet;
        molten.craters.clear();
        molten.eventLedger.events.clear();
        molten.surfaceWater = 0.0;
        molten.state.mantlePotentialKelvin = 2800.0;
        molten.surfaceKelvin = 2200.0;
        std::fill(molten.magmaShare.begin(), molten.magmaShare.end(), 1.0f);
        std::fill(molten.solidLid.begin(), molten.solidLid.end(), 0.0f);
        const double hBefore = mantle::mantleEnthalpyJm2(molten.state.mantlePotentialKelvin);
        const double tpBefore = molten.state.mantlePotentialKelvin;
        const PrimordialImpactor giantMolten{
            .id = 0x3004A7E0ULL, .arrivalYears = molten.time + 1.0e5,
            .direction = molten.grid->centre[0], .downrange = {0.0, 1.0, 0.0},
            .diameterM = 300'000.0, .velocityKmS = 20.0, .angleDeg = 45.0, .kind = ImpactorKind::Stony
        };
        molten.impactors = std::make_shared<const std::vector<PrimordialImpactor>>(std::vector{giantMolten});
        stepPlanetaryImpacts(molten, molten.time, molten.time + 2.0e5);
        const double hAfter = mantle::mantleEnthalpyJm2(molten.state.mantlePotentialKelvin);
        const double expectedMass = (std::numbers::pi / 6.0) * 3000.0 * std::pow(300'000.0, 3.0);
        const double expectedE = 0.5 * expectedMass * 20'000.0 * 20'000.0;
        const double sphereArea = 4.0 * std::numbers::pi * geometry::PlanetRadius * geometry::PlanetRadius;
        const double expectedDH = 0.30 * expectedE / sphereArea;
        require(molten.state.mantlePotentialKelvin > tpBefore
                    && std::abs((hAfter - hBefore) - expectedDH) < 0.02 * expectedDH
                    && molten.eventLedger.events.size() == 1
                    && molten.eventLedger.events.front().kind == PlanetaryEventKind::LargeImpact
                    && molten.eventLedger.events.front().energyJoules > 8.0e27,
                "300 km impactor on fully molten surface deposits conserved kinetic heat and records EventLedger entry");

        // 12b. Step-batching invariance of crater freshness: [t0, t0+4Myr] == [t0, t0+1Myr] + [t0+1Myr, t0+4Myr].
        SpherePlanet batched = unexcavatedPlanet;
        batched.craters.clear();
        std::fill(batched.magmaShare.begin(), batched.magmaShare.end(), 0.25f);
        std::fill(batched.solidLid.begin(), batched.solidLid.end(), 15'000.0f);
        std::fill(batched.velocity.begin(), batched.velocity.end(), geometry::Vec3{});
        const double t0 = batched.time;
        const PrimordialImpactor testBody{
            .id = 0xBA7C4101ULL, .arrivalYears = t0 + 1.0e6,
            .direction = batched.grid->centre[0], .downrange = {0.0, 1.0, 0.0},
            .diameterM = 5'000.0, .velocityKmS = 20.0, .angleDeg = 45.0, .kind = ImpactorKind::Stony
        };
        batched.impactors = std::make_shared<const std::vector<PrimordialImpactor>>(std::vector{testBody});
        SpherePlanet splitAtImpact = batched;
        SpherePlanet splitMid = batched;
        stepPlanetaryImpacts(batched, t0, t0 + 4.0e6);
        stepPlanetaryImpacts(splitAtImpact, t0, t0 + 1.0e6);
        stepPlanetaryImpacts(splitAtImpact, t0 + 1.0e6, t0 + 4.0e6);
        stepPlanetaryImpacts(splitMid, t0, t0 + 2.5e6);
        stepPlanetaryImpacts(splitMid, t0 + 2.5e6, t0 + 4.0e6);
        require(batched.craters.size() == 1 && splitAtImpact.craters.size() == 1 && splitMid.craters.size() == 1
                    && batched.craters[0].freshness < 0.99
                    && std::abs(batched.craters[0].freshness - splitAtImpact.craters[0].freshness) < 1e-12
                    && std::abs(batched.craters[0].freshness - splitMid.craters[0].freshness) < 1e-12,
                "crater freshness is strictly invariant to step batching");

        // 12c. Window-integrated dust injection drops ZERO events across 2-hour init cadence and
        //      conserves total injected dust identically between 2-hour and 15-minute steps.
        SpherePlanet hadeanDust = unexcavatedPlanet;
        hadeanDust.time = 0.1e9;
        const double tWin0 = 86400.0 * 172.0;
        const double tWinEnd = tWin0 + 36.0 * 7200.0; // 3-day init window
        const auto allWindowEv = impactEventsInWindow(hadeanDust, tWin0, tWinEnd);
        std::vector<uint64_t> fullIds;
        for (const auto& ev : allWindowEv) fullIds.push_back(ev.id);
        std::sort(fullIds.begin(), fullIds.end());
        fullIds.erase(std::unique(fullIds.begin(), fullIds.end()), fullIds.end());

        std::vector<uint64_t> step2hIds;
        for (int s = 0; s < 36; ++s) {
            const double a = tWin0 + double(s) * 7200.0;
            for (const auto& ev : impactEventsInWindow(hadeanDust, a, a + 7200.0))
                step2hIds.push_back(ev.id);
        }
        std::sort(step2hIds.begin(), step2hIds.end());
        step2hIds.erase(std::unique(step2hIds.begin(), step2hIds.end()), step2hIds.end());
        require(!fullIds.empty() && step2hIds == fullIds,
                "2-hour atmosphere init cadence captures 100% of dust events in the 3-day control window");

        SpectralAir air2h = makeSpectralAir(drySurface, 16);
        std::fill(air2h.dust.begin(), air2h.dust.end(), 0.0);
        SpectralAir air15m = air2h;
        for (int s = 0; s < 12; ++s)
            injectImpactEjectaDustForWindow(air2h, hadeanDust, tWin0 + double(s) * 7200.0, 7200.0);
        for (int s = 0; s < 96; ++s)
            injectImpactEjectaDustForWindow(air15m, hadeanDust, tWin0 + double(s) * 900.0, 900.0);
        double dust2hSum = 0.0, dust15mSum = 0.0;
        for (size_t i = 0; i < air2h.dust.size(); ++i) {
            dust2hSum += air2h.dust[i];
            dust15mSum += air15m.dust[i];
        }
        require(dust2hSum > 0.0 && std::abs(dust2hSum - dust15mSum) <= 1e-11 * std::max(1.0, dust15mSum),
                "window-integrated dust injection conserves total aerosol mass identically across 2h vs 15m steps");
    }

    // 13. #57-3: CHILI radiative benchmark override enforces fixed Bond albedo (0.10 vs 0.30) and clouds=OFF.
    {
        const radiation::HeatContext ctx = planetHeatContext(drySurface);
        const radiation::DryGasColumn dry{.carbonWeightPa = 1.96e7, .oxygenWeightPa = 0.0};
        radiation::PlanetRadiativeState rad010{}, rad030{};
        {
            const radiation::ScopedRadiativeOverride guard(radiation::RadiativeBenchmarkOverride{.fixedBondAlbedo = 0.10, .disableClouds = true});
            const radiation::PlanetClouds cl = radiation::preparePlanetClouds(ctx, dry, 1.0e4, 1500.0, 238.0, 100.0, true);
            require(cl.stock.massKgM2() == 0.0, "CHILI override disables cloud deck formation");
            rad010 = radiation::evaluatePlanetRadiation(ctx, cl, dry, 1.0e4, 0.0, 1500.0, 238.0, true);
        }
        {
            const radiation::ScopedRadiativeOverride guard(radiation::RadiativeBenchmarkOverride{.fixedBondAlbedo = 0.30, .disableClouds = true});
            const radiation::PlanetClouds cl = radiation::preparePlanetClouds(ctx, dry, 1.0e4, 1500.0, 238.0, 100.0, true);
            rad030 = radiation::evaluatePlanetRadiation(ctx, cl, dry, 1.0e4, 0.0, 1500.0, 238.0, true);
        }
        require(std::abs(rad010.bondAlbedo - 0.10) < 1e-12 && std::abs(rad030.bondAlbedo - 0.30) < 1e-12
                    && rad010.cloudLongwaveWm2 == 0.0 && rad030.cloudLongwaveWm2 == 0.0
                    && rad010.absorbedWm2 > rad030.absorbedWm2 + 40.0,
                "CHILI radiative override strictly respects 0.10 vs 0.30 Bond albedo with clouds disabled");
    }

    std::cout << "PASS [Impacts] chelyabinsk=" << chelyabinsk.airburstAltM * 0.001
              << "km barringerD=" << barringer.finalDiameterM
              << "m chicxulubD=" << chicxulub.finalDiameterM * 0.001
              << "km obliqueEll=" << obliqueIron.ellipticity
              << " impactCoolK=" << (dustyS.temperature - cleanS.temperature)
              << " preserved and resolved crater transfer OK\n";
}
