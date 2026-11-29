#include "sphere/fn/Impacts.hpp"
#include "sphere/fn/SpherePlanet.hpp"
#include "sphere/fn/SphereQuery.hpp"
#include "sphere/fn/SphereTectonics.hpp"
#include "geometry/constant/Sphere.hpp"
#include "planet/constant/Scale.hpp"

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <iostream>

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

    // 2. Deep-time Neukum & Ivanov (1994) bombardment flux decays smoothly from Hadean/LHB to present.
    const double fluxEarly = planetaryImpactFlux(0.15e9);
    const double fluxLhb = planetaryImpactFlux(0.65e9);
    const double fluxNow = planetaryImpactFlux(4.6e9);
    require(fluxEarly > fluxLhb && fluxLhb > fluxNow * 50.0 && fluxNow >= 1.0 && fluxNow < 1.1,
            "deep-time planetary impact flux peaks in Hadean/LHB and settles to ~1.0x at 4.6 Gyr");

    // 3. Conservative finite-volume crustal excavation on IcoGrid preserves exact felsic & basalt ledgers.
    SpherePlanet planet = evolveSpherePlanet(42, 4.6e9, 4);
    require(!planet.craters.empty(), "evolved 4.6 Gyr planet preserves deep-time impact craters");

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
    synthetic.cosReach = std::cos(synthetic.ejectaRadiusM / PlanetRadius);
    synthetic.freshness = 1.0;
    synthetic.excavatedOnGrid = false;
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
    simple.cosReach = std::cos(simple.ejectaRadiusM / PlanetRadius);
    simple.freshness = 1.0;
    simpleList.push_back(simple);

    auto dirAtDist = [](double distM) {
        const double ang = distM / PlanetRadius;
        return Vec3{std::sin(ang), 0.0, std::cos(ang)};
    };
    const ImpactRelief sCenter = evaluateImpactRelief(simpleList, dirAtDist(0.0), 0.0, 42);
    const ImpactRelief sRim = evaluateImpactRelief(simpleList, dirAtDist(600.0), 0.0, 42);
    const ImpactRelief sEjecta = evaluateImpactRelief(simpleList, dirAtDist(950.0), 0.0, 42);
    const ImpactRelief sEdgeIn = evaluateImpactRelief(simpleList, dirAtDist(simple.ejectaRadiusM * 0.995), 0.0, 42);
    const ImpactRelief sFar = evaluateImpactRelief(simpleList, dirAtDist(2500.0), 0.0, 42);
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
    tinyBasin.cosReach = std::cos(tinyBasin.ejectaRadiusM / PlanetRadius);
    tinyBasin.freshness = 1.0;
    tinyBasin.excavatedOnGrid = false;
    subGridPlanet.craters.push_back(tinyBasin);
    const bool subExc = applyCratersToPlanet(subGridPlanet);
    require(!subExc && !subGridPlanet.craters[0].excavatedOnGrid,
            "sub-grid crater with zero collar cells leaves excavatedOnGrid=false so analytic relief stays full strength");

    // Verify rifted continental daughter-block re-binding keeps craters on their true daughter continent.
    SpherePlanet riftPlanet = planet;
    riftPlanet.craters.clear();
    if (riftPlanet.tectonics.blocks.size() >= 2) {
        const CrustBlock& childA = riftPlanet.tectonics.blocks[0];
        const CrustBlock& childB = riftPlanet.tectonics.blocks[1];
        ImpactCrater rifted{};
        rifted.id = 0x21F70001ULL;
        rifted.blockId = childA.id; // stale parent ID now belonging to childA
        rifted.blockLocalDir = childB.restCenter; // point actually inside sibling childB
        rifted.unitDir = mulMat(childA.rot, childB.restCenter);
        rifted.formedAtYears = riftPlanet.time - 1.0e6;
        rifted.radiusM = 12000.0;
        rifted.depthM = 800.0;
        rifted.rimHeightM = 200.0;
        rifted.ejectaRadiusM = 36000.0;
        rifted.cosReach = std::cos(rifted.ejectaRadiusM / PlanetRadius);
        rifted.freshness = 1.0;
        riftPlanet.craters.push_back(rifted);
        stepPlanetaryImpacts(riftPlanet, riftPlanet.time, riftPlanet.time + 1.0e5);
        require(!riftPlanet.craters.empty() && riftPlanet.craters[0].blockId == childB.id,
                "syncCraterDrift re-binds craters from stale rifted parent block ID onto the daughter block containing blockLocalDir");
    }

    std::vector<ImpactCrater> complexList;
    ImpactCrater complex{};
    complex.id = 2;
    complex.unitDir = {0.0, 0.0, 1.0};
    complex.radiusM = 8000.0;
    complex.depthM = 900.0;
    complex.rimHeightM = 240.0;
    complex.centralPeakM = 320.0;
    complex.ejectaRadiusM = 24800.0;
    complex.cosReach = std::cos(complex.ejectaRadiusM / PlanetRadius);
    complex.freshness = 1.0;
    complexList.push_back(complex);
    const ImpactRelief cPeak = evaluateImpactRelief(complexList, dirAtDist(0.0), 0.0, 42);
    const ImpactRelief cFloor = evaluateImpactRelief(complexList, dirAtDist(3200.0), 0.0, 42);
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
    const Vec3 obs30km = dirAtDist(30000.0);
    const double slantM = std::hypot(30000.0, 24000.0);
    const ImpactLocalEffect atFlash = impactEffectAt({live}, obs30km, 1000.8);
    const ImpactLocalEffect atBoom = impactEffectAt({live}, obs30km, 1000.0 + slantM / 340.0 + 0.4);
    require(atFlash.flashIntensity > 0.25 && atFlash.blastOverpressurePa == 0.0,
            "bolide flashes brightly at detonation before acoustic shockwave arrives");
    require(atBoom.flashIntensity == 0.0 && atBoom.blastOverpressurePa > 200.0 && atBoom.boomEventId == live.id,
            "delayed acoustic blast overpressure arrives at sound speed ~slant/340 s later");

    // 6. Early LHB planet (0.7 Gyr) preserves fresher/denser bombardment record than weathered 4.6 Gyr planet.
    const SpherePlanet lhb = evolveSpherePlanet(42, 0.7e9, 4);
    require(lhb.craters.size() > planet.craters.size(),
            "Late Heavy Bombardment epoch (0.7 Gyr) preserves significantly more craters than weathered 4.6 Gyr planet");

    std::cout << "PASS [Impacts] chelyabinsk=" << chelyabinsk.airburstAltM * 0.001
              << "km barringerD=" << barringer.finalDiameterM
              << "m chicxulubD=" << chicxulub.finalDiameterM * 0.001
              << "km craters(4.6Ga)=" << planet.craters.size()
              << " craters(0.7Ga)=" << lhb.craters.size() << "\n";
}
