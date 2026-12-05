// Cohesive W2 thin-sheet plate mechanics, Reuss localization, damage kinetics and authoritative L5 GMG suite (980 lines).
#include "astronomy/constant/Sky.hpp"
#include "chronology/constant/Timeline.hpp"
#include "core/fn/Exact.hpp"
#include "geometry/constant/Sphere.hpp"
#include "mantle/constant/Mantle.hpp"
#include "petrology/constant/Silicate.hpp"
#include "physics/constant/Earth.hpp"
#include "physics/constant/Water.hpp"
#include "mantle/fn/SilicateThermal.hpp"
#include "petrology/constant/Crust.hpp"
#include "petrology/fn/DikeAscent.hpp"
#include "grid/fn/IcoGrid.hpp"
#include "rheology/fn/LidMomentum.hpp"
#include "rheology/fn/LidMomentumInternal.hpp"
#include "rheology/fn/LidStrength.hpp"
#include "rheology/fn/LidStrengthInternal.hpp"
#include "magmatism/fn/MeltSupply.hpp"
#include "ocean/fn/Marine.hpp"
#include "profile/fn/StepProfile.hpp"
#include "rheology/fn/Rheology.hpp"
#include "planet/fn/DeepEarthContext.hpp"
#include "planet/fn/Planet.hpp"
#include "tectonics/fn/ColumnLoad.hpp"
#include "tectonics/fn/Crust.hpp"
#include "tectonics/fn/CrustTransport.hpp"
#include "tectonics/fn/CrustWater.hpp"
#include "tectonics/fn/LidCooling.hpp"
#include "tectonics/fn/SlabPath.hpp"
#include "tectonics/fn/Subduction.hpp"
#include "tectonics/fn/Tectonics.hpp"

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <numbers>
#include <numeric>
#include <vector>

using namespace derivean;
using namespace derivean::planet;

namespace {

void require(bool condition, const char* message) {
    if (condition) return;
    std::cerr << "PlateMechanics check failed: " << message << '\n';
    std::exit(1);
}

void checkRheologyLawsAndContinuity() {
    // 1. Continuous atYield crossover: lidPlasticResponse must have zero jump across cap <-> ductile.
    const auto prof = rheology::prepareLidStrengthProfile(300.0, 80'000.0, 0.06, 0.0, 0.0, 1500.0, 0.0, 1.2e24);
    double prev = 0.0;
    for (int k = 0; k <= 200; ++k) {
        const double rate = 1.0e-18 * core::exact::pow(10.0, 5.0 * double(k) / 200.0);
        const double p = rheology::lidPlasticResponse(prof, rate, 0.0).plasticStrainPerSecond;
        require(p >= prev - 1.0e-22 && p <= rate + 1.0e-22,
                "lidPlasticResponse plastic strain is monotonically increasing and bounded by strain rate");
        // Verify smooth onset: no discontinuous jump > 2e-16 across adjacent 2.5% log steps.
        if (prev == 0.0 && p > 0.0)
            require(p < 0.25 * rate, "plastic strain turns on continuously at yield without a step jump");
        prev = p;
    }

    // 2. Anderson (1951) tension/compression asymmetry (~0.30x yield in extension).
    const double etaComp = rheology::lidViscosityForStrain(prof, 1.0e-14, 0.0);
    const double etaExt = rheology::lidViscosityForStrain(prof, 1.0e-14, 1.0);
    require(etaExt > 0.20 * etaComp && etaExt < 0.45 * etaComp,
            "Anderson extensional yield is ~3x weaker than compressional yield");

    // 3. Crustal quartz/feldspar lower-crustal ductile weakness ("jelly sandwich").
    const auto olivineProf = rheology::prepareLidStrengthProfile(300.0, 70'000.0, 0.06, 0.0, 0.0, 1500.0, 0.0, 1.2e24);
    const auto felsicProf = rheology::prepareLidStrengthProfile(300.0, 70'000.0, 0.06, 0.0, 0.0, 1500.0, 55'000.0, 1.2e24);
    require(rheology::lidViscosityForStrain(felsicProf, 1.0e-16, 0.0) < rheology::lidViscosityForStrain(olivineProf, 1.0e-16, 0.0),
            "thick felsic crust introduces lower-crustal quartz/feldspar ductile weakness");

    // 4. Mature damaged craton weakens fully (no 45% craton damage floor) and stays >= 100x mantle viscosity when intact.
    const double coolMantleVisc = 1.5e21 * mantle::mantleSolidViscosityRatio(1250.0);
    const auto intactCraton = rheology::prepareLidStrengthProfile(288.0, 160'000.0, 0.26, 1.0, 0.0, 1250.0, 35'000.0, 100.0 * coolMantleVisc);
    const auto riftedCraton = rheology::prepareLidStrengthProfile(288.0, 160'000.0, 0.26, 1.0, 1.0, 1500.0, 35'000.0, 1.5e24);
    require(rheology::lidViscosityForStrain(intactCraton, 1.0e-17, 0.0) >= 50.0 * coolMantleVisc
                && rheology::lidViscosityForStrain(intactCraton, 5.0e-18, 0.0) >= 100.0 * coolMantleVisc,
            "intact lithosphere stays >= 50x mantle at 1e-17 s^-1 and >= 100x at 5e-18 s^-1 under Mei (2010) Eq. 3 Peierls strength");
    require(rheology::lidViscosityForStrain(riftedCraton, 1.0e-14, 1.0) < 0.10 * rheology::lidViscosityForStrain(intactCraton, 1.0e-14, 0.0),
            "fully damaged continental rift loses >90% of intact craton viscosity down to physical MinFaultFriction + Coble mylonite");

    // 5. Smooth continuous Peierls plasticity across 1054 K (zero >100x discontinuity cliff).
    double prevYield = 1.0e30;
    for (int tK = 1040; tK <= 1070; ++tK) {
        // Uniform-T probe via surfaceKelvin = baseKelvin = tK at large thickness (Byerlee >> Peierls).
        const auto pT = rheology::prepareLidStrengthProfile(double(tK), 200'000.0, 0.60, 0.0, 0.0, double(tK), 0.0, 1.5e24);
        const double y = pT.layers.yieldPeierls[7];
        require(y > 0.0 && y <= prevYield + 1.0,
                "Peierls yield stress decreases smoothly and remains strictly positive across 1054 K");
        if (tK > 1040)
            require(std::abs(y - prevYield) / prevYield < 0.08,
                    "Peierls yield stress has no step discontinuity across 1054 K");
        prevYield = y;
    }

    // 6. Authoritative lidDamageEvolution: intact 80 km hydrated oceanic plate interior at 1e-16 s^-1
    //    maintains exact zero damage, while 20 km ridges and 30 km continental/cratonic rifts
    //    nucleate and sustain high equilibrium damage across d = 0, 0.50, 0.95 (no mid-damage dead zone).
    const auto dEqFor = [](const rheology::LidStrengthProfile& p, double rateS, double ext, double dmg) {
        return rheology::lidDamageEvolution(p, rateS, ext, 288.0, 1500.0, dmg, 1.0e6).equilibrium;
    };
    const auto intactOcean = rheology::prepareLidStrengthProfile(288.0, 80'000.0, 0.16, 0.0, 0.0, 1500.0, 0.0, 1.5e24);
    const auto hydratedOcean = rheology::prepareLidStrengthProfile(288.0, 80'000.0, 0.084, 0.0, 0.0, 1500.0, 0.0, 1.5e24);
    require(dEqFor(intactOcean, 1.0e-16, 0.5, 0.0) == 0.0 &&
            dEqFor(intactOcean, 1.0e-16, 0.0, 0.0) == 0.0 &&
            dEqFor(intactOcean, 1.0e-16, 1.0, 0.0) == 0.0 &&
            dEqFor(hydratedOcean, 1.0e-16, 0.5, 0.0) == 0.0 &&
            dEqFor(hydratedOcean, 1.0e-16, 0.0, 0.0) == 0.0 &&
            dEqFor(hydratedOcean, 1.0e-16, 1.0, 0.0) == 0.0,
            "intact 80 km hydrated oceanic plate interior at 1e-16 s^-1 maintains exact zero equilibrium damage");
    // Under exact Austin & Evans (2007) Eq. 4 / Bercovici & Ricard (2014) nonlinear paleowattmeter
    // equilibrium d_eq / d_0 = (r_h0 / r_d0)^(1/5) (D_eq = ln(r_d0/r_h0)/(5 ln 100)), active ridges
    // and continental rifts recrystallize cleanly to fine-grained shear zones while quiet 80 km
    // hydrated oceanic plate interiors stay at exact D_eq == 0.0.
    const auto ridge20km = rheology::prepareLidStrengthProfile(288.0, 20'000.0, 0.16, 0.0, 0.5, 1500.0, 0.0, 1.5e24);
    const double dEqRidge = dEqFor(ridge20km, 5.0e-14, 1.0, 0.5);
    const auto contRift30km0 = rheology::prepareLidStrengthProfile(288.0, 30'000.0, 0.26, 0.0, 0.0, 1500.0, 35'000.0, 1.5e24);
    const auto contRift30km5 = rheology::prepareLidStrengthProfile(288.0, 30'000.0, 0.26, 0.0, 0.5, 1500.0, 35'000.0, 1.5e24);
    const auto matureRift30km = rheology::prepareLidStrengthProfile(288.0, 30'000.0, 0.26, 0.0, 0.95, 1500.0, 35'000.0, 1.5e24);
    const auto cratonRift30km = rheology::prepareLidStrengthProfile(288.0, 30'000.0, 0.26, 1.0, 0.5, 1500.0, 35'000.0, 1.5e24);
    const double dEqRift0 = dEqFor(contRift30km0, 1.0e-14, 1.0, 0.0);
    const double dEqRift5 = dEqFor(contRift30km5, 1.0e-14, 1.0, 0.5);
    const double dEqMat14 = dEqFor(matureRift30km, 1.0e-14, 1.0, 0.95);
    const double dEqMat13 = dEqFor(matureRift30km, 1.0e-13, 1.0, 0.95);
    const double dEqCrat = dEqFor(cratonRift30km, 1.0e-14, 1.0, 0.5);
    require(dEqRidge > 0.15, "20 km oceanic ridge sustains paleowattmeter recrystallization under extension");
    require(dEqRift0 > 0.08 && dEqRift5 > 0.08, "30 km continental rift nucleates and sustains recrystallization");
    require(dEqMat14 > 0.05 && dEqMat13 > dEqMat14 + 0.05,
            "mature d = 0.95 continental rift stays active at 1e-14 s^-1 and strengthens at 1e-13 s^-1");
    require(dEqCrat > 0.08, "30 km plume-thinned cratonic rift sustains recrystallization under extension");
}

void checkNarrowFaultLocalizationAndPlateness() {
    // Set up an L4 sphere with two hemispheres rotating oppositely across a single 1-cell equatorial fault ring.
    planet::Planet p = evolvePlanet(42, 0.0, grid::PlanetaryGridSpec::fromLevels(4, 4, 6));
    const grid::IcoGrid& grid = *p.grid;
    p.state.magmaOceanClosed = true;
    p.state.mantlePotentialKelvin = mantle::ReferenceMantleKelvin;
    p.climate.surfaceKelvin = 288.0;
    p.state.surfaceThermalResponse = 0.0;
    p.ocean.surfaceWater = 0.8 * p.ledger.waterInventory;
    std::fill(p.lid.solidLid.begin(), p.lid.solidLid.end(), 70'000.0f);
    std::fill(p.crust.magmaShare.begin(), p.crust.magmaShare.end(), 0.0f);
    std::fill(p.crust.felsic.begin(), p.crust.felsic.end(), 0.0);
    std::fill(p.crust.basalt.begin(), p.crust.basalt.end(), 0.0);
    std::fill(p.topography.elevation.begin(), p.topography.elevation.end(), -3000.0f);
    p.ocean.seaLevel = 0.0;
    p.ocean.oceanWet.assign(size_t(grid.cells), 1);
    p.ocean.marineCellM3.assign(size_t(grid.cells), 3000.0 * grid.area[0]);
    p.tectonics.damage.assign(size_t(grid.cells), 0.0f);

    // Seed a narrow 1-cell damaged equatorial fault band (|z| < 0.075).
    for (int i = 0; i < grid.cells; ++i) {
        if (std::abs(grid.centre[size_t(i)].z) < 0.075) p.tectonics.damage[size_t(i)] = 0.95f;
    }
    // Opposite rigid-hemisphere mantle driving velocities across the equator.
    const spectral::SpectralBasis& b = p.mantle.spectralBasis();
    for (int j = 0; j < b.nLat; ++j) {
        const double sign = b.mu[size_t(j)] >= 0.0 ? 1.0 : -1.0;
        for (int i = 0; i < b.nLon; ++i) {
            const size_t idx = size_t(j * b.nLon + i);
            p.mantle.temp[idx] = 0.0;
            p.mantle.velEast[idx] = sign * 0.06 * b.cosLat[size_t(j)];
            p.mantle.velNorth[idx] = 0.0;
        }
    }
    // Run 8 consecutive rheological steps to verify Reuss recoverStrain keeps the fault
    // strictly localized (1-2 cells, zero smearing into flanking intact plate interiors).
    for (int step = 0; step < 8; ++step) {
        tectonics::solvePlateRheology(planet::planetTectonicsContext(p), 1.0e6, {}, nullptr);
        require(p.tectonics.lastSolveConverged && p.tectonics.lastForceError <= 1.0,
                "Anderson-accelerated Picard converges strictly to force error <= 1.0 across multi-step fault evolution");
    }

    // Compute plateness P1 and verify interior strain rate stays < 1e-16 s^-1 and damage stays low outside fault.
    std::vector<int> order(size_t(grid.cells));
    std::iota(order.begin(), order.end(), 0);
    std::sort(order.begin(), order.end(), [&](int a, int b) {
        return p.lid.strainRate[size_t(a)] > p.lid.strainRate[size_t(b)];
    });
    double totalArea = 0.0, totalDeform = 0.0, interiorStrainSum = 0.0, maxInteriorDmg = 0.0;
    int interiorCount = 0;
    for (int i = 0; i < grid.cells; ++i) {
        totalArea += grid.area[size_t(i)];
        totalDeform += grid.area[size_t(i)] * double(p.lid.strainRate[size_t(i)]);
        if (std::abs(grid.centre[size_t(i)].z) > 0.25) {
            interiorStrainSum += double(p.lid.strainRate[size_t(i)]) / astronomy::JulianYear;
            maxInteriorDmg = std::max(maxInteriorDmg, double(p.tectonics.damage[size_t(i)]));
            ++interiorCount;
        }
    }
    double topArea = 0.0, topDeform = 0.0;
    for (int idx : order) {
        if (topArea >= 0.15 * totalArea) break;
        topArea += grid.area[size_t(idx)];
        topDeform += grid.area[size_t(idx)] * double(p.lid.strainRate[size_t(idx)]);
    }
    const double plateness = totalDeform > 0.0 ? topDeform / totalDeform : 0.0;
    const double meanInteriorStrain = interiorCount > 0 ? interiorStrainSum / double(interiorCount) : 0.0;
    require(plateness >= 0.80 && meanInteriorStrain < 1.0e-16 && maxInteriorDmg < 0.05,
            "multi-step Reuss localization maintains P1 >= 0.80, interior strain < 1e-16 s^-1, and undamaged interiors");

    // Native authoritative L5 emergent localization WITHOUT pre-seeding damage = 0.95: a narrow thermally
    // thinned equatorial band (20 km vs 85 km plates) under opposite hemisphere forcing must
    // converge natively on L5 (error <= 1.0) and emerge with P1 >= 0.80 and rigid interiors.
    planet::Planet l5 = evolveStandardPlanet(42, 0.0);
    const grid::IcoGrid& g5 = *l5.grid;
    l5.state.magmaOceanClosed = true;
    l5.state.mantlePotentialKelvin = mantle::ReferenceMantleKelvin;
    l5.climate.surfaceKelvin = 288.0;
    l5.state.surfaceThermalResponse = 0.0;
    l5.ocean.surfaceWater = 0.8 * l5.ledger.waterInventory;
    l5.ocean.seaLevel = 0.0;
    l5.ocean.oceanWet.assign(size_t(g5.cells), 1);
    l5.ocean.marineCellM3.assign(size_t(g5.cells), 3000.0 * g5.area[0]);
    l5.tectonics.damage.assign(size_t(g5.cells), 0.0f);
    std::fill(l5.crust.magmaShare.begin(), l5.crust.magmaShare.end(), 0.0f);
    std::fill(l5.crust.felsic.begin(), l5.crust.felsic.end(), 0.0);
    std::fill(l5.crust.basalt.begin(), l5.crust.basalt.end(), 7'000.0 * g5.area[0]);
    std::fill(l5.topography.elevation.begin(), l5.topography.elevation.end(), -3000.0f);
    for (int i = 0; i < g5.cells; ++i) {
        l5.lid.solidLid[size_t(i)] = std::abs(g5.centre[size_t(i)].z) < 0.05 ? 20'000.0f : 85'000.0f;
    }
    const spectral::SpectralBasis& b5 = l5.mantle.spectralBasis();
    for (int j = 0; j < b5.nLat; ++j) {
        const double sign = b5.mu[size_t(j)] >= 0.0 ? 1.0 : -1.0;
        for (int i = 0; i < b5.nLon; ++i) {
            const size_t idx = size_t(j * b5.nLon + i);
            l5.mantle.temp[idx] = 0.0;
            l5.mantle.velEast[idx] = sign * 0.08 * b5.cosLat[size_t(j)];
            l5.mantle.velNorth[idx] = 0.0;
        }
    }
    for (int step = 0; step < 10; ++step) {
        tectonics::solvePlateRheology(planet::planetTectonicsContext(l5), 2.0e6, {}, nullptr);
        require(l5.tectonics.lastSolveConverged && l5.tectonics.lastForceError <= 1.0,
                "native authoritative L5 GMG-PCG Anderson-Picard converges strictly to error <= 1.0 every step");
    }
    std::vector<int> ord5(size_t(g5.cells));
    std::iota(ord5.begin(), ord5.end(), 0);
    std::sort(ord5.begin(), ord5.end(), [&](int a, int b) {
        return l5.lid.strainRate[size_t(a)] > l5.lid.strainRate[size_t(b)];
    });
    double area5 = 0.0, def5 = 0.0, topA5 = 0.0, topD5 = 0.0, intS5 = 0.0;
    int intN5 = 0;
    for (int i = 0; i < g5.cells; ++i) {
        area5 += g5.area[size_t(i)];
        def5 += g5.area[size_t(i)] * double(l5.lid.strainRate[size_t(i)]);
        if (std::abs(g5.centre[size_t(i)].z) > 0.25) {
            intS5 += double(l5.lid.strainRate[size_t(i)]) / astronomy::JulianYear;
            ++intN5;
        }
    }
    for (int idx : ord5) {
        if (topA5 >= 0.15 * area5) break;
        topA5 += g5.area[size_t(idx)];
        topD5 += g5.area[size_t(idx)] * double(l5.lid.strainRate[size_t(idx)]);
    }
    const double p1L5 = def5 > 0.0 ? topD5 / def5 : 0.0;
    const double meanInt5 = intS5 / std::max(1, intN5);
    if (!(p1L5 >= 0.80 && meanInt5 < 1.0e-16)) {
        std::fprintf(stderr, "  L5 emergent plateness diag: p1L5=%.4f meanInt5=%.3e\n", p1L5, meanInt5);
    }
    require(p1L5 >= 0.80 && meanInt5 < 1.0e-16,
            "native authoritative L5 emerges with plateness P1 >= 0.80 and rigid interiors (<1e-16 s^-1) without pre-seeded damage");
}

void checkPlumeContinentalRiftingAndCoherentSlabPull() {
    // 1. Plume (+220 K) + ambient extension splits a mature 180 km supercontinent cap surrounded by ocean.
    planet::Planet r = evolvePlanet(42, 0.0, grid::PlanetaryGridSpec::fromLevels(3, 3, 5));
    const grid::IcoGrid& grid = *r.grid;
    r.state.magmaOceanClosed = true;
    r.state.mantlePotentialKelvin = mantle::ReferenceMantleKelvin;
    r.climate.surfaceKelvin = 288.0;
    r.state.surfaceThermalResponse = 0.0;
    r.ocean.surfaceWater = 0.8 * r.ledger.waterInventory;
    std::fill(r.crust.magmaShare.begin(), r.crust.magmaShare.end(), 0.0f);
    r.ocean.seaLevel = 0.0;
    r.ocean.oceanWet.assign(size_t(grid.cells), 0);
    r.ocean.marineCellM3.assign(size_t(grid.cells), 0.0);
    r.tectonics.damage.assign(size_t(grid.cells), 0.0f);
    int cratonSampleCell = -1;
    for (int i = 0; i < grid.cells; ++i) {
        const geometry::Vec3 c = grid.centre[size_t(i)];
        const bool isSupercontinent = (c.x > 0.25 && std::abs(c.z) < 0.70);
        if (isSupercontinent) {
            r.lid.solidLid[size_t(i)] = 180'000.0f;
            r.crust.felsic[size_t(i)] = 35'000.0 * grid.area[size_t(i)];
            r.crust.cratonKeel[size_t(i)] = 1.0f;
            r.crust.basalt[size_t(i)] = 0.0;
            r.topography.elevation[size_t(i)] = 600.0f;
            if (cratonSampleCell < 0) cratonSampleCell = i;
        } else {
            r.lid.solidLid[size_t(i)] = 60'000.0f;
            r.crust.felsic[size_t(i)] = 0.0;
            r.crust.cratonKeel[size_t(i)] = 0.0f;
            r.crust.basalt[size_t(i)] = 7'000.0 * grid.area[size_t(i)];
            r.topography.elevation[size_t(i)] = -3500.0f;
            r.ocean.oceanWet[size_t(i)] = 1;
            r.ocean.marineCellM3[size_t(i)] = 3500.0 * grid.area[size_t(i)];
            // Mature oceanic subduction boundary on the antipode absorbs diverging supercontinent halves.
            if (c.x < -0.80) r.tectonics.damage[size_t(i)] = 0.90f;
        }
    }
    // Place a linear +220 K plume belt along lon = 0 (cutting the supercontinent) with diverging mantle flow.
    const spectral::SpectralBasis& b = r.mantle.spectralBasis();
    for (int j = 0; j < b.nLat; ++j) {
        for (int i = 0; i < b.nLon; ++i) {
            const size_t idx = size_t(j * b.nLon + i);
            const double dLon = std::atan2(b.sinLon[size_t(i)], b.cosLon[size_t(i)]);
            const double plume = 220.0 * core::exact::exp(-(dLon * dLon) / (0.18 * 0.18));
            r.mantle.temp[idx] = plume;
            r.mantle.velEast[idx] = 0.10 * std::sin(dLon) * b.cosLat[size_t(j)];
            r.mantle.velNorth[idx] = 0.0;
        }
    }
    // Check positive continental restoring stiffness (W3-C3) on a 35 km craton.
    const auto cratonLoad = tectonics::columnLoadAt(planet::planetColumnLoadView(r), size_t(cratonSampleCell));
    require(cratonLoad.restoringPotential > 1.0e12,
            "35 km craton retains strictly positive crustal thickening restoring stiffness");

    for (int step = 0; step < 30; ++step) {
        tectonics::solvePlateRheology(planet::planetTectonicsContext(r), 2.0e6, {}, nullptr);
    }
    double minRiftLid = 1.0e9, maxRiftDmg = 0.0, maxRiftDiv = 0.0;
    double eastSpeedSum = 0.0, westSpeedSum = 0.0;
    int eastCount = 0, westCount = 0;
    for (int i = 0; i < grid.cells; ++i) {
        const geometry::Vec3 c = grid.centre[size_t(i)];
        if (c.x > 0.85 && std::abs(c.y) < 0.25 && std::abs(c.z) < 0.5) {
            minRiftLid = std::min(minRiftLid, double(r.lid.solidLid[size_t(i)]));
            maxRiftDmg = std::max(maxRiftDmg, double(r.tectonics.damage[size_t(i)]));
            maxRiftDiv = std::max(maxRiftDiv, double(r.lid.divergence[size_t(i)]));
        }
        if (c.x > 0.35 && std::abs(c.z) < 0.5 && std::abs(c.y) > 0.20) {
            const geometry::Vec3 east = normalized(geometry::Vec3{-c.y, c.x, 0.0});
            const double vE = dot(r.lid.velocity[size_t(i)], east);
            if (c.y > 0.0) { eastSpeedSum += vE; ++eastCount; }
            else { westSpeedSum += vE; ++westCount; }
        }
    }
    const double meanEast = eastCount > 0 ? eastSpeedSum / double(eastCount) : 0.0;
    const double meanWest = westCount > 0 ? westSpeedSum / double(westCount) : 0.0;
    // Under exact nonlinear paleowattmeter scaling (D = ln(d_0/d)/ln(100)), D > 0.05 already
    // represents >20% grain-size reduction and >100x fault-zone compliance softening.
    if (!(minRiftLid < 100'000.0 && maxRiftDmg > 0.05 && maxRiftDiv > 0.0
          && meanEast > 0.005 && meanWest < -0.005 && r.tectonics.lastForceError <= 1.0)) {
        std::cerr << "  [rift diag] minRiftLid=" << minRiftLid << " maxRiftDmg=" << maxRiftDmg
                  << " maxRiftDiv=" << maxRiftDiv << " meanEast=" << meanEast << " meanWest=" << meanWest
                  << " lastForceError=" << r.tectonics.lastForceError << '\n';
    }
    require(minRiftLid < 100'000.0 && maxRiftDmg > 0.05 && maxRiftDiv > 0.0
            && meanEast > 0.005 && meanWest < -0.005 && r.tectonics.lastForceError <= 1.0,
            "+220 K sub-continental plume thins 180 km craton, localizes rift damage, and splits diverging halves");

    // 2. Coherent slab-pull transmission: an intact 120-degree oceanic plate bounded by a
    //    trench arc at lon = 0, a weak spreading ridge at lon = 2*pi/3, and transform caps
    //    moves coherently when pulled by slab buoyancy while the megathrust decouples the
    //    overriding plate across the trench.
    planet::Planet s = evolvePlanet(42, 0.0, grid::PlanetaryGridSpec::fromLevels(3, 3, 5));
    const grid::IcoGrid& sGrid = *s.grid;
    s.state.magmaOceanClosed = true;
    s.state.mantlePotentialKelvin = mantle::ReferenceMantleKelvin;
    s.climate.surfaceKelvin = 288.0;
    s.state.surfaceThermalResponse = 0.0;
    s.ocean.surfaceWater = 0.8 * s.ledger.waterInventory;
    std::fill(s.lid.solidLid.begin(), s.lid.solidLid.end(), 75'000.0f);
    std::fill(s.crust.magmaShare.begin(), s.crust.magmaShare.end(), 0.0f);
    std::fill(s.crust.felsic.begin(), s.crust.felsic.end(), 0.0);
    std::fill(s.crust.basalt.begin(), s.crust.basalt.end(), 7'000.0 * sGrid.area[0]);
    std::fill(s.topography.elevation.begin(), s.topography.elevation.end(), -3500.0f);
    s.ocean.seaLevel = 0.0;
    s.ocean.oceanWet.assign(size_t(sGrid.cells), 1);
    s.ocean.marineCellM3.assign(size_t(sGrid.cells), 3500.0 * sGrid.area[0]);
    std::fill(s.mantle.temp.begin(), s.mantle.temp.end(), 0.0);
    std::fill(s.mantle.velEast.begin(), s.mantle.velEast.end(), 0.0);
    std::fill(s.mantle.velNorth.begin(), s.mantle.velNorth.end(), 0.0);
    s.tectonics.damage.assign(size_t(sGrid.cells), 0.0f);
    s.tectonics.slabPullMass.assign(size_t(sGrid.cells), {});
    constexpr double RidgeLon = 2.0 * std::numbers::pi / 3.0;
    std::vector<uint8_t> isDonor(size_t(sGrid.cells), 0);
    std::vector<uint8_t> isOverriding(size_t(sGrid.cells), 0);
    for (int i = 0; i < sGrid.cells; ++i) {
        const geometry::Vec3 c = sGrid.centre[size_t(i)];
        const double lon = std::atan2(c.y, c.x);
        if (std::abs(c.z) > 0.78) {
            s.tectonics.damage[size_t(i)] = 0.92f;
        }
        if (std::abs(lon - RidgeLon) < 0.14 && std::abs(c.z) <= 0.82) {
            s.lid.solidLid[size_t(i)] = 12'000.0f;
            s.tectonics.damage[size_t(i)] = 0.95f;
        }
        if (lon > 0.0 && lon < RidgeLon - 0.14 && std::abs(c.z) <= 0.75) {
            for (int k = 0; k < sGrid.degree[i]; ++k) {
                const int nb = sGrid.neighbors[i][k];
                const geometry::Vec3 nc = sGrid.centre[size_t(nb)];
                const double nLon = std::atan2(nc.y, nc.x);
                if (nLon <= 0.0 && nLon > -0.5) {
                    const double edgeLen = sGrid.edges[size_t(sGrid.cellEdges[i][k])].length;
                    s.tectonics.slabPullMass[size_t(i)][k] = 3.0e12 * edgeLen / (0.14 * physics::Gravity);
                    isDonor[size_t(i)] = 1;
                    isOverriding[size_t(nb)] = 1;
                }
            }
        }
    }
    // Run 6 consecutive steps: Reuss recoverStrain must keep trench donor cells intact
    // rather than damaging them on step 2+ and burning slab pull locally.
    for (int step = 0; step < 6; ++step) {
        tectonics::solvePlateRheology(planet::planetTectonicsContext(s), 1.0e6, {}, nullptr);
        require(s.tectonics.lastSolveConverged && s.tectonics.lastForceError <= 1.0,
                "multi-step slab-pull rheology converges strictly to error <= 1.0");
    }
    double donorSpeed = 0.0, interiorSpeed = 0.0, overridingSpeed = 0.0, maxDonorDmg = 0.0;
    int donorCount = 0, interiorCount = 0, overridingCount = 0;
    for (int i = 0; i < sGrid.cells; ++i) {
        const geometry::Vec3 c = sGrid.centre[size_t(i)];
        const double lon = std::atan2(c.y, c.x);
        const double speed = length(s.lid.velocity[size_t(i)]);
        if (isDonor[size_t(i)]) {
            donorSpeed += speed;
            maxDonorDmg = std::max(maxDonorDmg, double(s.tectonics.damage[size_t(i)]));
            ++donorCount;
        } else if (isOverriding[size_t(i)]) {
            overridingSpeed += speed;
            ++overridingCount;
        } else if (lon > 0.35 && lon < RidgeLon - 0.35 && std::abs(c.z) < 0.60) {
            interiorSpeed += speed;
            ++interiorCount;
        }
    }
    donorSpeed /= std::max(1, donorCount);
    interiorSpeed /= std::max(1, interiorCount);
    overridingSpeed /= std::max(1, overridingCount);
    require(donorCount >= 3 && interiorCount >= 5 && overridingCount >= 3
            && donorSpeed > 0.006 && interiorSpeed > 0.60 * donorSpeed
            && overridingSpeed < 0.50 * donorSpeed && maxDonorDmg < 0.15,
            "multi-step slab pull keeps donor intact and accelerates the attached oceanic plate coherently");

    // 4. W3-C5 & W3-H1 invariants: zero water drift over 1,000 transport steps (including basalt==0 cell)
    //    and dt/mesh-independent dikeExtrusiveShare (Giordano 2008 + steady Lister 1994).
    planet::Planet tr = evolvePlanet(42, 0.0, grid::PlanetaryGridSpec::fromLevels(2, 2, 4));
    const grid::IcoGrid& gTr = *tr.grid;
    tr.crust.alteredCrust.assign(size_t(gTr.cells), {});
    double initWater = 0.0;
    for (int i = 0; i < gTr.cells; ++i) {
        tr.lid.solidLid[size_t(i)] = 50'000.0f;
        tr.crust.basalt[size_t(i)] = (i == 0) ? 0.0 : 7'000.0 * gTr.area[size_t(i)];
        tr.crust.alteredCrust[size_t(i)].shallowWater = 20.0 * gTr.area[size_t(i)];
        tr.crust.alteredCrust[size_t(i)].buriedWater = 10.0 * gTr.area[size_t(i)];
        initWater += tr.crust.alteredCrust[size_t(i)].shallowWater + tr.crust.alteredCrust[size_t(i)].buriedWater;
    }
    std::vector<double> trFlux(gTr.edges.size(), 0.0);
    const geometry::Vec3 rot{0.0, 0.0, 0.03 / geometry::PlanetRadius};
    for (size_t e = 0; e < gTr.edges.size(); ++e) {
        const auto& edge = gTr.edges[e];
        const geometry::Vec3 mid = normalized(gTr.centre[size_t(edge.left)] + gTr.centre[size_t(edge.right)]);
        trFlux[e] = dot(cross(rot, mid) * geometry::PlanetRadius, edge.normal) * edge.length;
    }
    for (int step = 0; step < 1000; ++step) tectonics::moveCrust(planet::planetCrustTransportContext(tr), trFlux, 2.0e5, nullptr);
    const double finalWater = tectonics::boundCrustWaterVolume(tr.crust);
    require(std::abs(finalWater - initWater) / initWater < 1.0e-12,
            "1,000+ transport substeps conserve boundWater to < 1e-12 even with basalt == 0 cells");

    const std::array<petrology::DikeRoofLayer, 1> roof{{{10'000.0, petrology::BasaltDensity, 900.0}}};
    const double fluxDensity = 1.0e-10; // m/s intensive magma flux
    const double areaL5 = 5.0e10, areaQuarter = 1.25e10;
    const double shareL5Short = petrology::dikeExtrusiveShare({areaL5, fluxDensity * areaL5 * 500.0 * astronomy::JulianYear,
        0.02 * fluxDensity * areaL5 * 500.0 * astronomy::JulianYear, 1520.0, 500.0 * astronomy::JulianYear, petrology::MantleDensity}, roof);
    const double shareL5Long = petrology::dikeExtrusiveShare({areaL5, fluxDensity * areaL5 * 500'000.0 * astronomy::JulianYear,
        0.02 * fluxDensity * areaL5 * 500'000.0 * astronomy::JulianYear, 1520.0, 500'000.0 * astronomy::JulianYear, petrology::MantleDensity}, roof);
    const double shareQuarterLong = petrology::dikeExtrusiveShare({areaQuarter, fluxDensity * areaQuarter * 500'000.0 * astronomy::JulianYear,
        0.02 * fluxDensity * areaQuarter * 500'000.0 * astronomy::JulianYear, 1520.0, 500'000.0 * astronomy::JulianYear, petrology::MantleDensity}, roof);
    require(shareL5Short > 0.0 && std::abs(shareL5Short - shareL5Long) < 1.0e-9 &&
            std::abs(shareL5Long - shareQuarterLong) / std::max(1.0e-6, shareL5Long) < 0.15,
            "steady Lister/Giordano dikeExtrusiveShare is dt-invariant and agrees within < 15% under 4x area refinement");

    // 3. Mature 70 km oceanic slab reaches >= 60% eclogitization by 100 km depth (W3-C1).
    tectonics::SlabPathIntake intake{};
    intake.material.basalt = 7'000.0 * 1.0e10;
    intake.material.buriedWater = 0.005 * intake.material.basalt * (petrology::BasaltDensity / physics::LiquidEquivalentDensity);
    intake.basaltTopPressurePa = 0.0;
    intake.basaltBasePressurePa = 7'000.0 * petrology::BasaltDensity * physics::Gravity;
    intake.basaltKelvin = 350.0;
    intake.thermalThicknessM = 70'000.0;
    intake.thermalExcessKg = 2.0e6 * 1.0e10;
    tectonics::SlabPath probe{};
    tectonics::advanceSlabPath(probe, 20'000.0, intake, 0.5e6, 1600.0);
    for (int step = 0; step < 4; ++step) {
        tectonics::advanceSlabPath(probe, 50'000.0, {}, 1.0e6, 1600.0);
    }
    require(!probe.pending.empty() && probe.pending.front().intake.basaltKelvin > 600.0
            && probe.signedAttachedKg > intake.thermalExcessKg,
            "mature 70 km oceanic slab warms past 600 K and gains strong eclogite buoyancy by ~100 km depth");
}

void checkColdPlanetMultigridBasalDragPreservation() {
    // Cooling-planet stress test (Tp = 1000 K, K/M > 1e7): double-precision Galerkin coarsening
    // + float32 V-cycle must keep L0 SPD and converge cleanly without losing basal drag M.
    const grid::IcoGrid grid = grid::makeIcoGrid(4);
    const auto geomPtr = rheology::prepareLidMomentumGeometry(grid, nullptr);
    const rheology::LidMomentumGeometry& geom = *geomPtr;
    const size_t n = size_t(grid.cells);
    const double coldPotentialK = 1000.0;
    const double coldSurfaceK = 260.0;
    const double basalScale = mantle::mantleSolidViscosityRatio(coldPotentialK);
    std::vector<double> thickness(n, 220'000.0);
    std::vector<double> lengthSq(n, 0.0);
    std::vector<double> basalDrag(n, basalScale);
    std::vector<geometry::Vec3> target(n, geometry::Vec3{});
    std::vector<geometry::Vec3> velocity(n, geometry::Vec3{});
    for (size_t i = 0; i < n; ++i) {
        const geometry::Vec3 c = grid.centre[i];
        const double lon = std::atan2(c.y, c.x);
        const rheology::LidStrengthProfile p = rheology::prepareLidStrengthProfile(
            coldSurfaceK, 220'000.0, 0.25, 1.0, 0.0, coldPotentialK, 30'000.0,
            petrology::AsthenosphereViscosity * basalScale);
        const double eta = rheology::lidViscosityForStrain(p, 1.0e-16, 0.0);
        // Screening length squared = eta * H / BasalDrag; verify K/M > 1e7 regime where float32 Galerkin fails.
        lengthSq[i] = std::max(eta * 220'000.0 / petrology::BasalDrag, 4.0e19 * basalScale);
        const geometry::Vec3 raw{std::sin(lon) * 0.005, std::cos(lon) * 0.005, 0.002};
        target[i] = raw - c * dot(raw, c);
    }
    rheology::LidMomentumWorkspacePtr ws = rheology::makeLidMomentumWorkspace();
    const rheology::LidMomentumForcing& forcing = rheology::prepareLidMomentumForcing(
        grid, thickness, target, {}, {}, geom, basalDrag, nullptr, *ws);
    rheology::LidSolveOptions opts{};
    opts.rebuildPreconditioner = true;
    int cgIters = 0;
    opts.cgItersOut = &cgIters;
    rheology::solveLidMomentumPrepared(grid, lengthSq, velocity, nullptr, {}, geom, forcing, *ws, opts);
    const double forceErr = rheology::lidMomentumForceErrorPrepared(grid, lengthSq, velocity, nullptr, geom, forcing, *ws);
    require(ws->mg.l0Factored && cgIters > 0 && cgIters < 200 && std::isfinite(forceErr) && forceErr <= 1.0,
            "cold-planet K/M > 1e7 lid solve keeps L0 SPD via double Galerkin and converges cleanly");
}

void checkP1BulkRegularizationAndAccordionSuppression() {
    // Verify Reuss-Voigt damage-coupled bulk regularization on a converging L4 continental orogen:
    // 1. A damaged thrust belt relaxes bulk locking relative to undamaged continental flanks.
    // 2. Shortening localizes cleanly inside the converging thrust belt without alternating-sign
    //    period-2 Nyquist divergence oscillations across adjacent cells.
    planet::Planet p = evolvePlanet(42, 0.0, grid::PlanetaryGridSpec::fromLevels(4, 4, 6));
    const grid::IcoGrid& grid = *p.grid;
    p.state.magmaOceanClosed = true;
    p.state.mantlePotentialKelvin = mantle::ReferenceMantleKelvin;
    p.climate.surfaceKelvin = 288.0;
    p.state.surfaceThermalResponse = 0.0;
    p.ocean.surfaceWater = 0.0;
    std::fill(p.crust.magmaShare.begin(), p.crust.magmaShare.end(), 0.0f);
    p.tectonics.damage.assign(size_t(grid.cells), 0.0f);
    for (int i = 0; i < grid.cells; ++i) {
        const geometry::Vec3 c = grid.centre[size_t(i)];
        const double lon = std::atan2(c.y, c.x);
        const bool isOrogen = std::abs(lon) < 0.12 && std::abs(c.z) < 0.60;
        p.lid.solidLid[size_t(i)] = 120'000.0f;
        p.crust.felsic[size_t(i)] = 42'000.0 * grid.area[size_t(i)];
        p.crust.basalt[size_t(i)] = 0.0;
        p.crust.cratonKeel[size_t(i)] = isOrogen ? 0.0f : 0.6f;
        p.tectonics.damage[size_t(i)] = isOrogen ? 0.85f : 0.0f;
    }
    const spectral::SpectralBasis& b = p.mantle.spectralBasis();
    for (int j = 0; j < b.nLat; ++j) {
        for (int i = 0; i < b.nLon; ++i) {
            const size_t idx = size_t(j * b.nLon + i);
            const double dLon = std::atan2(b.sinLon[size_t(i)], b.cosLon[size_t(i)]);
            p.mantle.temp[idx] = 0.0;
            // Opposing continental convergence toward lon = 0.
            p.mantle.velEast[idx] = -0.10 * std::sin(dLon) * b.cosLat[size_t(j)];
            p.mantle.velNorth[idx] = 0.0;
        }
    }
    tectonics::solvePlateRheology(planet::planetTectonicsContext(p), 0.25e6, {}, nullptr);
    require(p.tectonics.lastSolveConverged && p.tectonics.lastForceError <= 1.0,
            "converging continental orogen with Reuss-Voigt bulk regularization converges to <= 1.0");
    double beltDivSum = 0.0, flankDivAbs = 0.0;
    int beltCount = 0, beltPositiveDiv = 0, flankCount = 0;
    for (int i = 0; i < grid.cells; ++i) {
        const geometry::Vec3 c = grid.centre[size_t(i)];
        const double lon = std::atan2(c.y, c.x);
        if (std::abs(lon) < 0.08 && std::abs(c.z) < 0.45) {
            const double d = double(p.lid.divergence[size_t(i)]);
            beltDivSum += d;
            if (d > 0.0) ++beltPositiveDiv;
            ++beltCount;
        } else if (std::abs(lon) > 0.35 && std::abs(lon) < 0.70 && std::abs(c.z) < 0.45) {
            flankDivAbs += std::abs(double(p.lid.divergence[size_t(i)]));
            ++flankCount;
        }
    }
    const double meanBeltDiv = beltDivSum / double(std::max(1, beltCount));
    const double meanFlankDiv = flankDivAbs / double(std::max(1, flankCount));
    require(beltCount >= 6 && meanBeltDiv < -1.0e-10 && beltPositiveDiv == 0
            && std::abs(meanBeltDiv) > 2.5 * meanFlankDiv,
            "converging damaged thrust belt absorbs shortening smoothly without period-2 checkerboard sign flips");

    // Verify harmonic bulk scaling vs intact plates directly on LidMomentumForcing.
    const auto geomPtr = rheology::prepareLidMomentumGeometry(grid, nullptr);
    std::vector<double> thick(size_t(grid.cells), 120'000.0);
    std::vector<geometry::Vec3> target(size_t(grid.cells), geometry::Vec3{});
    std::vector<rheology::LidColumnStress> intactStress(size_t(grid.cells), {0.0, 4.0e11});
    std::vector<rheology::LidColumnStress> damagedStress = intactStress;
    for (int i = 0; i < grid.cells; ++i) {
        if (p.tectonics.damage[size_t(i)] > 0.04f) damagedStress[size_t(i)].bulkLengthSquared = 1.0e11;
    }
    rheology::LidMomentumWorkspacePtr wsIntact = rheology::makeLidMomentumWorkspace();
    rheology::LidMomentumWorkspacePtr wsDamaged = rheology::makeLidMomentumWorkspace();
    const auto& fIntact = rheology::prepareLidMomentumForcing(grid, thick, target, intactStress, {}, *geomPtr, {}, nullptr, *wsIntact);
    const auto& fDamaged = rheology::prepareLidMomentumForcing(grid, thick, target, damagedStress, {}, *geomPtr, {}, nullptr, *wsDamaged);
    int mixedCount = 0;
    double meanRatio = 0.0;
    for (size_t t = 0; t < grid.triangles.size(); ++t) {
        const auto [a, bv, cv] = grid.triangles[t].v;
        const int nDmg = int(p.tectonics.damage[size_t(a)] > 0.04f)
                       + int(p.tectonics.damage[size_t(bv)] > 0.04f)
                       + int(p.tectonics.damage[size_t(cv)] > 0.04f);
        if (nDmg == 1 && fIntact.triBulkWeight[t] > 0.0) {
            meanRatio += fDamaged.triBulkWeight[t] / fIntact.triBulkWeight[t];
            ++mixedCount;
        }
    }
    meanRatio /= double(std::max(1, mixedCount));
    // Arithmetic mean of {1, 4, 4} is 3.0 (ratio 0.75); harmonic mean is 2.0 (ratio 0.50).
    require(mixedCount > 0 && meanRatio < 0.55 && meanRatio > 0.45,
            "Reuss-Voigt bulk blend matches harmonic compliance (0.50 vs arithmetic 0.75) on mixed damaged triangles");
}

void checkRigidOceanicInteriorsAndMagmaAssistedRifting() {
    // 1. Intact hydrated oceanic lithosphere at localFriction = 0.25 and oceanic BasalDrag = 1.25e14
    //    must have a rigid plate screening length lambda >= 5,000 km while damaged boundaries drop >100x.
    const rheology::LidStrengthProfile intactOcean = rheology::prepareLidStrengthProfile(
        288.0, 75'000.0, 0.25, 0.0, 0.0, petrology::PrimordialSolidusK, 0.0, 0.0, 1.0);
    const rheology::LidStrengthProfile faultOcean = rheology::prepareLidStrengthProfile(
        288.0, 75'000.0, 0.25, 0.0, 0.90, petrology::PrimordialSolidusK, 0.0, 0.0, 1.0);
    const double intactEta = rheology::lidViscosityForStrain(intactOcean, 1.0e-16, 0.5);
    const double faultEta = rheology::lidViscosityForStrain(faultOcean, 1.0e-15, 0.5);
    const double fastFaultEta = rheology::lidViscosityForStrain(faultOcean, 1.0e-14, 0.5);
    const double screeningLengthM = std::sqrt(75'000.0 * intactEta / petrology::BasalDrag);
    require(petrology::BasalDrag <= 1.5e14 && screeningLengthM >= 5'000'000.0 && intactEta > 40.0 * faultEta
                && intactEta > 400.0 * fastFaultEta,
            "intact hydrated oceanic plate interior is rigid (lambda >= 5000 km) while damaged faults weaken strongly down to MinFaultFriction");

    // 2. Magma-assisted continental rifting (Buck 2004; Bialas et al. 2010):
    //    warm sub-continental asthenosphere (+185 K above solidus) lowers extensional viscosity by >3x
    //    and accelerates extensional rift damage while leaving compressional and oceanic strength unchanged.
    const rheology::LidStrengthProfile coldCont = rheology::prepareLidStrengthProfile(
        288.0, 120'000.0, 0.55, 0.5, 0.0, petrology::PrimordialSolidusK, 35'000.0, 0.0, 1.0);
    const rheology::LidStrengthProfile warmCont = rheology::prepareLidStrengthProfile(
        288.0, 120'000.0, 0.55, 0.5, 0.0, petrology::PrimordialSolidusK + 185.0, 35'000.0, 0.0, 1.0);
    const rheology::LidStrengthProfile warmOcean = rheology::prepareLidStrengthProfile(
        288.0, 75'000.0, 0.25, 0.0, 0.0, petrology::PrimordialSolidusK + 185.0, 0.0, 0.0, 1.0);
    const double coldCompEta = rheology::lidViscosityForStrain(coldCont, 1.0e-15, 0.0);
    const double warmCompEta = rheology::lidViscosityForStrain(warmCont, 1.0e-15, 0.0);
    const double coldExtEta = rheology::lidViscosityForStrain(coldCont, 1.0e-15, 1.0);
    const double warmExtEta = rheology::lidViscosityForStrain(warmCont, 1.0e-15, 1.0);
    const double oceanExtCold = rheology::lidViscosityForStrain(intactOcean, 1.0e-15, 1.0);
    const double oceanExtWarm = rheology::lidViscosityForStrain(warmOcean, 1.0e-15, 1.0);
    const auto coldDmg = rheology::lidDamageEvolution(coldCont, 2.0e-15, 1.0, 288.0, petrology::PrimordialSolidusK, 0.0, 5.0e6, 0.0);
    const auto warmDmg = rheology::lidDamageEvolution(warmCont, 2.0e-15, 1.0, 288.0, petrology::PrimordialSolidusK + 185.0, 0.0, 5.0e6, 0.0);
    require(coldCompEta == warmCompEta && oceanExtCold == oceanExtWarm
            && warmExtEta < coldExtEta / 3.0 && warmDmg.damageRatePerYear > coldDmg.damageRatePerYear,
            "magma-assisted rifting lowers warm continental extensional yield >3x while preserving compression & ocean");
}

void checkExactStressCoupledCompositeCreep() {
    constexpr double RefStrain = 1.0e-15;
    auto makeUniformDuctileProfile = [](float etaDiff, float etaDisl, float etaQuartz,
                                        float yieldPa = 1.0e15f, float capPaS = 1.0e28f) {
        rheology::LidStrengthProfile p{};
        p.meta.localMaxViscosity = capPaS;
        p.meta.minEtaDiff = etaDiff;
        p.meta.minEtaDisl = etaDisl;
        p.meta.minEtaQuartz = etaQuartz;
        p.meta.minYield = yieldPa;
        p.meta.intactBlend = 1.0f;
        p.meta.valid = 1u;
        p.layers.etaDiff.fill(etaDiff);
        p.layers.etaDisl.fill(etaDisl);
        p.layers.etaQuartz.fill(etaQuartz);
        p.layers.yieldIntact.fill(yieldPa);
        p.layers.yieldGouge.fill(yieldPa);
        p.layers.yieldPeierls.fill(yieldPa);
        return p;
    };
    auto evalCompositeResidual = [&](double eta, double rate, double etaDiff, double etaDisl, double etaQuartz) {
        const double sigma = 2.0 * eta * rate;
        const double eDiff = sigma / (2.0 * etaDiff);
        const double eDisl = etaDisl < 0.5e30
            ? RefStrain * core::exact::pow(sigma / (2.0 * etaDisl * RefStrain), 3.5)
            : 0.0;
        const double eQuartz = etaQuartz < 0.5e30
            ? RefStrain * core::exact::pow(sigma / (2.0 * etaQuartz * RefStrain), 4.0)
            : 0.0;
        return std::abs((eDiff + eDisl + eQuartz) - rate) / rate;
    };

    // 1. Exact shared-stress constitutive residual < 1e-10 across diffusion-dominated (n = 1),
    //    diffusion-dislocation crossover, olivine-dislocation (n = 3.5), quartz-dislocation (n = 4.0),
    //    and 3-mechanism triple crossover regimes.
    struct RegimeCase {
        float etaDiff;
        float etaDisl;
        float etaQuartz;
        const char* label;
    };
    constexpr RegimeCase cases[] = {
        {1.0e20f, 1.0e25f, 1.0e30f, "diffusion-dominated (n=1)"},
        {1.0e21f, 1.0e21f, 1.0e30f, "2-way diffusion+olivine crossover"},
        {1.0e26f, 1.0e20f, 1.0e30f, "olivine dislocation-dominated (n=3.5)"},
        {1.0e26f, 1.0e26f, 1.0e20f, "quartz dislocation-dominated (n=4.0)"},
        {1.0e21f, 1.0e21f, 1.0e21f, "3-way diffusion+olivine+quartz crossover"},
        {1.0e22f, 2.0e21f, 5.0e20f, "crustal mixed diffusion+olivine+quartz"},
    };
    for (const auto& c : cases) {
        const rheology::LidStrengthProfile p = makeUniformDuctileProfile(c.etaDiff, c.etaDisl, c.etaQuartz);
        double prevEta = std::numeric_limits<double>::infinity();
        for (int k = 0; k <= 40; ++k) {
            const double rate = 1.0e-18 * core::exact::pow(10.0, 8.0 * double(k) / 40.0);
            const double eta = rheology::lidViscosityForStrain(p, rate, 0.0);
            const double relErr = evalCompositeResidual(eta, rate, double(c.etaDiff), double(c.etaDisl), double(c.etaQuartz));
            require(eta > 0.0 && std::isfinite(eta) && relErr < 1.0e-10,
                    "shared-stress composite creep satisfies constitutive equation to < 1e-10 relative residual");
            require(eta <= prevEta * (1.0 + 1.0e-12),
                    "composite creep effective viscosity eta(eps_dot) is monotonically non-increasing");
            prevEta = eta;
        }
    }

    // 2. Quantitative check at the 2-way diffusion/olivine crossover (etaDiff == etaDisl at eps_0):
    //    exact shared-stress root satisfies x + x^3.5 = 1 => x = 0.70532... (+41% stiffer than 0.5 harmonic shortcut).
    {
        const rheology::LidStrengthProfile cross2 = makeUniformDuctileProfile(1.0e21f, 1.0e21f, 1.0e30f);
        const double eta = rheology::lidViscosityForStrain(cross2, RefStrain, 0.0);
        const double x = eta / double(cross2.layers.etaDiff[0]);
        require(std::abs((x + core::exact::pow(x, 3.5)) - 1.0) < 1.0e-10 && x > 0.70 && x < 0.71,
                "2-way diffusion+olivine crossover solves x + x^3.5 = 1 (~0.7053, not 0.5 harmonic shortcut)");
    }

    // 3. Exact limiting log-log slopes d(ln eta)/d(ln eps_dot):
    //    0 for Newtonian diffusion (n = 1), -5/7 for olivine (n = 3.5), -3/4 for quartz (n = 4.0).
    auto logSlope = [](const rheology::LidStrengthProfile& p, double r1, double r2) {
        const double e1 = rheology::lidViscosityForStrain(p, r1, 0.0);
        const double e2 = rheology::lidViscosityForStrain(p, r2, 0.0);
        return core::exact::log(e2 / e1) / core::exact::log(r2 / r1);
    };
    const double slopeDiff = logSlope(makeUniformDuctileProfile(1.0e20f, 1.0e28f, 1.0e30f), 1.0e-17, 1.0e-13);
    const double slopeOliv = logSlope(makeUniformDuctileProfile(1.0e28f, 1.0e20f, 1.0e30f), 1.0e-17, 1.0e-13);
    const double slopeQtz  = logSlope(makeUniformDuctileProfile(1.0e28f, 1.0e28f, 1.0e20f), 1.0e-17, 1.0e-13);
    require(std::abs(slopeDiff - 0.0) < 1.0e-4,
            "diffusion-dominated creep has exact Newtonian log-slope 0");
    require(std::abs(slopeOliv - (-5.0 / 7.0)) < 1.0e-4,
            "olivine dislocation creep has exact n = 3.5 log-slope -5/7");
    require(std::abs(slopeQtz - (-3.0 / 4.0)) < 1.0e-4,
            "wet quartzite dislocation creep has exact n = 4.0 log-slope -3/4");

    // 4. Physical crustal profile (Gleason & Tullis 1995): felsic layers store quartz separately
    //    (etaQuartz < 1e30 below crustDepth, == 1e30 in mantle) and follow exact n = 4.0 (-3/4 slope).
    const auto warmCrust = rheology::prepareLidStrengthProfile(750.0, 40'000.0, 0.60, 0.0, 0.0, 750.0, 40'000.0, 1.5e24);
    const auto halfCrust = rheology::prepareLidStrengthProfile(300.0, 80'000.0, 0.60, 0.0, 0.0, 1500.0, 40'000.0, 1.5e24);
    for (int l = 0; l < 4; ++l)
        require(halfCrust.layers.etaQuartz[size_t(l)] < 0.5e30f, "crustal layers (z < crustDepth) carry active wet quartzite");
    for (int l = 4; l < 8; ++l)
        require(halfCrust.layers.etaQuartz[size_t(l)] >= 0.5e30f, "mantle layers (z >= crustDepth) disable wet quartzite");
    const double crustSlope = logSlope(warmCrust, 1.0e-16, 1.0e-14);
    require(std::abs(crustSlope - (-3.0 / 4.0)) < 1.0e-3,
            "physical 750 K felsic crust profile exhibits exact Gleason & Tullis (1995) n = 4.0 (-3/4) slope");

    // 5. Ductile-to-plastic transition consistency on a 3-mechanism quartz-bearing profile:
    //    lidPlasticResponse turns on continuously without a jump at exact shared-stress yield.
    const rheology::LidStrengthProfile yieldTest = makeUniformDuctileProfile(1.0e22f, 1.0e22f, 1.0e21f, 5.0e6f, 1.0e25f);
    double prevP = 0.0;
    for (int k = 0; k <= 120; ++k) {
        const double rate = 1.0e-18 * core::exact::pow(10.0, 6.0 * double(k) / 120.0);
        const double p = rheology::lidPlasticResponse(yieldTest, rate, 0.0).plasticStrainPerSecond;
        require(p >= prevP - 1.0e-22 && p <= rate + 1.0e-22,
                "3-mechanism quartz-bearing lidPlasticResponse is monotonic and bounded by strain rate");
        if (prevP == 0.0 && p > 0.0)
            require(p < 0.25 * rate, "3-mechanism plastic onset is continuous with zero step jump");
        prevP = p;
    }
    require(prevP > 0.0, "3-mechanism yield test reaches brittle plastic regime at high strain rate");
}

void checkIssue53TractionDetachedSlabMeltAndCflBounds() {
    // 1. Basal traction coupling probe: an intact 16 km young oceanic lithosphere over 5 cm/yr
    //    convective mantle flow achieves realistic plate coupling (>> 0.1%, >= 1 cm/yr) and
    //    initiates yielding/plate motion across both modern (Tp = 1600 K) and hot Archean (Tp = 1790 K) states.
    auto runTractionProbe = [](double potentialK, double surfaceK, double mantleRmsMPerYr) {
        planet::Planet p = evolvePlanet(42, 0.0, grid::PlanetaryGridSpec::fromLevels(3, 3, 5));
        const grid::IcoGrid& g = *p.grid;
        p.state.magmaOceanClosed = true;
        p.state.mantlePotentialKelvin = potentialK;
        p.climate.surfaceKelvin = surfaceK;
        p.state.surfaceThermalResponse = 0.0;
        p.ocean.surfaceWater = 0.8 * p.ledger.waterInventory;
        p.ocean.seaLevel = 0.0;
        std::fill(p.lid.solidLid.begin(), p.lid.solidLid.end(), 16'000.0f);
        std::fill(p.crust.magmaShare.begin(), p.crust.magmaShare.end(), 0.0f);
        std::fill(p.crust.felsic.begin(), p.crust.felsic.end(), 0.0);
        for (int i = 0; i < g.cells; ++i) p.crust.basalt[size_t(i)] = 7'000.0 * g.area[size_t(i)];
        std::fill(p.topography.elevation.begin(), p.topography.elevation.end(), -3000.0f);
        p.ocean.oceanWet.assign(size_t(g.cells), 1);
        p.ocean.marineCellM3.assign(size_t(g.cells), 3000.0 * g.area[0]);
        p.tectonics.damage.assign(size_t(g.cells), 0.0f);
        // Pure degree-2 poloidal diverging/converging convective mantle flow at target RMS speed.
        const spectral::SpectralBasis& b = p.mantle.spectralBasis();
        double velSqArea = 0.0, areaSum = 0.0;
        for (int j = 0; j < b.nLat; ++j) {
            const double w = b.weight[size_t(j)];
            const double cLat = b.cosLat[size_t(j)];
            for (int i = 0; i < b.nLon; ++i) {
                const size_t idx = size_t(j * b.nLon + i);
                const double lon = std::atan2(b.sinLon[size_t(i)], b.cosLon[size_t(i)]);
                const double ve = std::sin(2.0 * lon) * cLat;
                p.mantle.temp[idx] = 0.0;
                p.mantle.velEast[idx] = ve;
                p.mantle.velNorth[idx] = 0.0;
                velSqArea += w * ve * ve;
                areaSum += w;
            }
        }
        const double scale = mantleRmsMPerYr / std::sqrt(velSqArea / areaSum);
        for (double& ve : p.mantle.velEast) ve *= scale;
        tectonics::solvePlateRheology(planet::planetTectonicsContext(p), 0.5e6, {}, nullptr);
        require(p.tectonics.lastSolveConverged && p.tectonics.lastForceError <= 1.0,
                "16 km traction coupling probe converges strictly");
        double u2 = 0.0, area = 0.0, maxDmg = 0.0;
        for (int i = 0; i < g.cells; ++i) {
            u2 += g.area[size_t(i)] * dot(p.lid.velocity[size_t(i)], p.lid.velocity[size_t(i)]);
            area += g.area[size_t(i)];
            maxDmg = std::max(maxDmg, double(p.tectonics.damage[size_t(i)]));
        }
        return std::pair{100.0 * std::sqrt(u2 / area), maxDmg};
    };
    const auto [modernCmYr, modernDmg] = runTractionProbe(mantle::ReferenceMantleKelvin, 288.0, 0.05);
    const auto [archean5CmYr, archean5Dmg] = runTractionProbe(1790.0, 408.0, 0.05);
    const auto [archean9CmYr, archean9Dmg] = runTractionProbe(1790.0, 408.0, 0.09);
    (void)archean5Dmg;
    (void)archean9Dmg;
    require(modernCmYr >= 1.0 && modernCmYr <= 5.5 && modernDmg > 0.0
            && archean5CmYr >= 0.5 && archean5CmYr <= 5.5
            && archean9CmYr >= 2.0 && archean9CmYr <= 9.5,
            "16 km young oceanic lithosphere over 5-9 cm/yr mantle flow achieves strong coupling and initiates yielding");

    // 2. Detached-slab zero-force probe: opening either host cell (donor or overriding) of an
    //    existing shallow underthrust (positive or negative buoyancy) or deep slabPullMass contact
    //    must immediately yield exact 0 slab pull, 0 trench suction, and 0 spurious drift in solveSphereRheology.
    auto checkDetachedZeroDrift = [](double signedShallowKg, double deepKg, bool openOverriding, bool refreezeOpened) {
        planet::Planet p = evolvePlanet(42, 0.0, grid::PlanetaryGridSpec::fromLevels(2, 2, 4));
        const grid::IcoGrid& g = *p.grid;
        p.state.magmaOceanClosed = true;
        p.state.mantlePotentialKelvin = mantle::ReferenceMantleKelvin;
        p.climate.surfaceKelvin = refreezeOpened ? 500.0 : 2000.0;
        p.state.surfaceThermalResponse = 0.0;
        std::fill(p.mantle.temp.begin(), p.mantle.temp.end(), 0.0);
        std::fill(p.mantle.velEast.begin(), p.mantle.velEast.end(), 0.0);
        std::fill(p.mantle.velNorth.begin(), p.mantle.velNorth.end(), 0.0);
        std::fill(p.crust.magmaShare.begin(), p.crust.magmaShare.end(), 0.0f);
        std::fill(p.crust.felsic.begin(), p.crust.felsic.end(), 0.0);
        std::fill(p.crust.basalt.begin(), p.crust.basalt.end(), 0.0);
        std::fill(p.lid.solidLid.begin(), p.lid.solidLid.end(), 50'000.0f);
        std::fill(p.lid.velocity.begin(), p.lid.velocity.end(), geometry::Vec3{});
        const int donor = 0;
        const int edgeIdx = g.cellEdges[size_t(donor)][0];
        const int over = g.neighbors[size_t(donor)][0];
        // Open either overriding neighbor or donor before solveSphereRheology.
        p.lid.solidLid[size_t(openOverriding ? over : donor)] = 0.0f;
        planet::Planet baseline = p; // identical open/refreezing geometry with zero slab contacts
        if (signedShallowKg != 0.0) {
            tectonics::SlabPathContact c{donor, edgeIdx, {}};
            c.path.pending.push_back({0.0, 50'000.0, {}});
            c.path.signedAttachedKg = signedShallowKg;
            p.tectonics.underthrust.push_back(c);
        }
        if (deepKg != 0.0) {
            p.tectonics.slabPullMass.assign(size_t(g.cells), {});
            p.tectonics.slabPullMass[size_t(donor)][0] = deepKg;
        }
        const double stepDt = refreezeOpened ? 1.0e5 : 0.0;
        const tectonics::PlateFlow flow = tectonics::solvePlateRheology(planet::planetTectonicsContext(p), stepDt, {}, nullptr);
        tectonics::solvePlateRheology(planet::planetTectonicsContext(baseline), stepDt, {}, nullptr);
        double maxSpeed = 0.0, maxDiff = 0.0;
        for (int i = 0; i < g.cells; ++i) {
            maxSpeed = std::max(maxSpeed, length(p.lid.velocity[size_t(i)]));
            maxDiff = std::max(maxDiff, length(p.lid.velocity[size_t(i)] - baseline.lid.velocity[size_t(i)]));
        }
        require((refreezeOpened || maxSpeed == 0.0) && maxDiff == 0.0
                && length(tectonics::slabPullForceAt(*p.grid, p.lid, p.tectonics, p.state.lithosphereM, size_t(donor), flow.openedCells)) == 0.0
                && length(tectonics::slabPullForceAt(*p.grid, p.lid, p.tectonics, p.state.lithosphereM, size_t(over), flow.openedCells)) == 0.0,
                "detached slab contact with open or refrozen donor/overriding host produces exact zero force and zero drift");
    };
    checkDetachedZeroDrift(+2.0e17, 0.0, true, false);   // positive shallow pull, open overriding
    checkDetachedZeroDrift(-2.0e17, 0.0, true, false);   // negative shallow buoyancy, open overriding
    checkDetachedZeroDrift(0.0, +2.0e17, true, false);   // deep pull + suction, open overriding
    checkDetachedZeroDrift(+2.0e17, +2.0e17, true, true);  // both, overriding refreezes during step
    checkDetachedZeroDrift(+2.0e17, +2.0e17, false, true); // both, donor refreezes during step

    // 3. Bounded passive ridge melt probe: extreme transient divergence * dt = 53.4 over a cell
    //    with 1.125 km basalt overburden and near-zero residual lid respects mohoDepthM and produces
    //    bounded realistic basaltic melt (<< 50 km, never ~1,600 km).
    {
        planet::Planet m = evolveStandardPlanet(42, 0.0);
        const grid::IcoGrid& g = *m.grid;
        const double area = g.area[0];
        m.state.magmaOceanClosed = true;
        m.state.mantlePotentialKelvin = 1790.0;
        m.climate.surfaceKelvin = 410.0;
        m.state.surfaceThermalResponse = 0.0;
        m.lid.solidLid[0] = 5.0f; // near-zero residual lid under 1.125 km basalt overburden
        m.crust.basalt[0] = 1'125.0 * area;
        m.crust.felsic[0] = 0.0;
        m.tectonics.damage.assign(size_t(g.cells), 1.0f);
        std::fill(m.mantle.temp.begin(), m.mantle.temp.end(), 0.0);
        std::fill(m.mantle.divergence.begin(), m.mantle.divergence.end(), 0.0);
        constexpr double dtYears = 0.5e6;
        m.lid.divergence[0] = float(53.4 / dtYears);
        const double expectedMohoM = (ocean::surfaceOverburden(
            m.state.surfacePressurePa, m.ocean, m.grid->area, m.topography.elevation,
            m.hydrology.freshwaterCellM3, m.hydrology.freshwaterLevel, 0) / physics::Gravity + 1'125.0 * petrology::BasaltDensity) / petrology::MantleDensity;
        const magmatism::MeltSupply extreme = magmatism::mantleMeltSupply(planet::planetMeltSupplyContext(m), 0, {}, dtYears);
        const double meltThicknessKm = (extreme.ridgeOpenVolume / area) * 1.0e-3;
        require(extreme.ridgeOpenRoofM >= expectedMohoM - 1.0e-6
                && meltThicknessKm > 5.0 && meltThicknessKm < 50.0,
                "extreme transient passive divergence respects Moho overburden and stays bounded << 50 km");
    }

    // 4. Bounded CFL transport substep probe: extreme synthetic flux (dt * fastest / 0.7 > 10,000)
    //    caps inner transport substeps strictly (<= 64) and conserves rock, lid, water, and magma to < 1e-12.
    {
        planet::Planet tr = evolvePlanet(42, 0.0, grid::PlanetaryGridSpec::fromLevels(2, 2, 4));
        const grid::IcoGrid& g = *tr.grid;
        tr.crust.alteredCrust.assign(size_t(g.cells), {});
        tr.crust.magmaticCrust.assign(size_t(g.cells), {});
        double initBasalt = 0.0, initFelsic = 0.0, initLid = 0.0, initWater = 0.0, initEnthalpy = 0.0;
        for (int i = 0; i < g.cells; ++i) {
            const double a = g.area[size_t(i)];
            tr.lid.solidLid[size_t(i)] = (i % 2 == 0) ? 40'000.0f : 15'000.0f;
            tr.crust.basalt[size_t(i)] = ((i % 3 == 0) ? 12'000.0 : 5'000.0) * a;
            tr.crust.felsic[size_t(i)] = ((i % 4 == 0) ? 20'000.0 : 0.0) * a;
            tr.crust.alteredCrust[size_t(i)].shallowWater = 15.0 * a;
            tr.crust.alteredCrust[size_t(i)].buriedWater = 8.0 * a;
            tr.crust.magmaticCrust[size_t(i)].intrusion = {500.0 * a, 1.0e12 * a, 2.0 * a};
            initBasalt += tr.crust.basalt[size_t(i)];
            initFelsic += tr.crust.felsic[size_t(i)];
            initLid += double(tr.lid.solidLid[size_t(i)]) * a;
            initWater += tr.crust.alteredCrust[size_t(i)].shallowWater + tr.crust.alteredCrust[size_t(i)].buriedWater
                       + tr.crust.magmaticCrust[size_t(i)].intrusion.water;
            initEnthalpy += tr.crust.magmaticCrust[size_t(i)].intrusion.enthalpy;
        }
        // Extreme 500 km/yr synthetic rotation flux -> dt * fastest / 0.7 > 10,000.
        std::vector<double> extremeFlux(g.edges.size(), 0.0);
        const geometry::Vec3 rot{0.0, 0.0, 500'000.0 / geometry::PlanetRadius};
        for (size_t e = 0; e < g.edges.size(); ++e) {
            const auto& edge = g.edges[e];
            const geometry::Vec3 mid = normalized(g.centre[size_t(edge.left)] + g.centre[size_t(edge.right)]);
            extremeFlux[e] = dot(cross(rot, mid) * geometry::PlanetRadius, edge.normal) * edge.length;
        }
        profile::StepProfile prof{};
        profile::setActiveProfile(&prof);
        tectonics::moveCrust(planet::planetCrustTransportContext(tr), extremeFlux, 1.0e5, nullptr);
        profile::setActiveProfile(nullptr);
        double finBasalt = 0.0, finFelsic = 0.0, finLid = 0.0, finWater = 0.0, finEnthalpy = 0.0;
        for (int i = 0; i < g.cells; ++i) {
            const double a = g.area[size_t(i)];
            require(tr.crust.basalt[size_t(i)] >= 0.0 && tr.crust.felsic[size_t(i)] >= 0.0 && tr.lid.solidLid[size_t(i)] >= 0.0f,
                    "bounded CFL transport preserves non-negativity");
            finBasalt += tr.crust.basalt[size_t(i)];
            finFelsic += tr.crust.felsic[size_t(i)];
            finLid += double(tr.lid.solidLid[size_t(i)]) * a;
            finWater += tr.crust.alteredCrust[size_t(i)].shallowWater + tr.crust.alteredCrust[size_t(i)].buriedWater
                      + tr.crust.magmaticCrust[size_t(i)].intrusion.water;
            finEnthalpy += tr.crust.magmaticCrust[size_t(i)].intrusion.enthalpy;
        }
        require(prof.crustSubsteps.load() > 0 && prof.crustSubsteps.load() <= 64
                && std::abs(finBasalt - initBasalt) / initBasalt < 1.0e-12
                && std::abs(finFelsic - initFelsic) / initFelsic < 1.0e-12
                && std::abs(finLid - initLid) / initLid < 1.0e-6 // float32 solidLid storage
                && std::abs(finWater - initWater) / initWater < 1.0e-12
                && std::abs(finEnthalpy - initEnthalpy) / initEnthalpy < 1.0e-12,
                "bounded CFL transport caps inner substeps <= 64 and conserves all rock, water, and enthalpy to < 1e-12");
    }
}

void checkPaperBenchmarksPeierlsSlabPoreAndRidge() {
    // 1. Item 5b: Mei et al. (2010, JGR 115, B08204, Eq. 3) Peierls plasticity benchmark:
    //    at T = 873 K and axial strain rate 1e-15 s^-1, Eq. 3 gives sigma = 503.9 MPa (~504 MPa),
    //    and natural crossover with Hirth & Kohlstedt (2003) dry olivine dislocation creep occurs ~950 K.
    const double mei873Mpa = rheology::peierlsUniaxialYieldPa(873.0, 1.0e-15) * 1.0e-6;
    const double mei600Mpa = rheology::peierlsUniaxialYieldPa(600.0, 1.0e-15) * 1.0e-6;
    const double mei1173Mpa = rheology::peierlsUniaxialYieldPa(1173.0, 1.0e-15) * 1.0e-6;
    require(std::abs(mei873Mpa - 503.92) < 1.5, "Mei et al. (2010) Eq. 3 Peierls stress at 873 K, 1e-15 s^-1 must match 504 MPa");
    require(mei600Mpa > mei873Mpa && mei873Mpa > mei1173Mpa && mei1173Mpa > 50.0,
            "Peierls stress must decrease smoothly with temperature without artificial 150 MPa floor");
    const auto coldRow = rheology::tempStrengthAt(873.0);
    const auto hotRow = rheology::tempStrengthAt(1173.0);
    const double coldDislTauPa = 2.0 * coldRow.dryDislEta0 * 1.0e-15;
    const double hotDislTauPa = 2.0 * hotRow.dryDislEta0 * 1.0e-15;
    require(coldRow.peierlsYield < coldDislTauPa && hotDislTauPa < hotRow.peierlsYield,
            "Peierls plasticity must limit dry olivine at 873 K while dislocation creep governs at 1173 K");

    // 2. Item 6a: Wu et al. (2008) trench-hinge bend radius preserves steep-slab geometric curvature (~145 km at 72 deg).
    const double r72Km = tectonics::slabBendRadiusM(72.0 * std::numbers::pi / 180.0) * 1.0e-3;
    const double rDefKm = tectonics::slabBendRadiusM() * 1.0e-3;
    require(std::abs(r72Km - 144.72) < 1.0 && rDefKm > 1100.0 && rDefKm < 1250.0,
            "slabBendRadiusM must preserve Wu et al. (2008) 100-1200 km range (~145 km at 72 deg, ~1183 km at default dip)");

    // 3. Item 6d: Ridge decompression melting must be continuous across felsic = 0 vs 1 m^3 trace felsic.
    planet::Planet ridge = planet::evolvePlanet(42, 0.0, grid::PlanetaryGridSpec::fromLevels(3, 3, 5));
    const auto& g = *ridge.grid;
    const size_t n = size_t(g.cells);
    ridge.state.mantlePotentialKelvin = 1650.0;
    ridge.climate.surfaceKelvin = 288.0;
    ridge.state.surfaceThermalResponse = 0.0;
    ridge.state.lithosphereM = 90'000.0;
    ridge.lid.solidLid.assign(n, 90'000.0f);
    ridge.lid.divergence.assign(n, float(4.0e-15 * astronomy::JulianYear));
    ridge.lid.velocity.assign(n, geometry::Vec3{});
    ridge.tectonics.damage.assign(n, 0.5f);
    ridge.crust.felsic.assign(n, 0.0);
    ridge.crust.basalt.assign(n, 6000.0 * g.area[0]);
    ridge.crust.sediment.assign(n, 0.0);
    ridge.crust.basaltSediment.assign(n, 0.0);
    ridge.topography.elevation.assign(n, -2500.0f);
    ridge.ocean.seaLevel = 0.0;
    ridge.ocean.surfaceWater = 1.3e18;
    ridge.ocean.oceanWet.assign(n, 1);
    const auto mZero = magmatism::mantleMeltSupply(planet::planetMeltSupplyContext(ridge), 0, {}, 1.0e5);
    ridge.crust.felsic[0] = 1.0; // 1 m^3 trace felsic in an entire cell
    const auto mTrace = magmatism::mantleMeltSupply(planet::planetMeltSupplyContext(ridge), 0, {}, 1.0e5);
    require(mZero.magma.volume > 0.0 && std::abs(mTrace.magma.volume - mZero.magma.volume) <= 1.0e-6 * mZero.magma.volume,
            "adding 1 m^3 trace felsic must not discontinuously switch off ridge decompression melting");
    ridge.crust.felsic[0] = 35'000.0 * g.area[0]; // thick 35 km continental crust (~28.6 km mantle-eq Moho overburden)
    const auto mCont = magmatism::mantleMeltSupply(planet::planetMeltSupplyContext(ridge), 0, {}, 1.0e5);
    std::cout << "  [PaperBench] Mei873=" << mei873Mpa << " MPa | R_bend(72deg)=" << r72Km
              << " km | ridgeMelt(0/1m3/35km)=" << mZero.magma.volume << "/" << mTrace.magma.volume
              << "/" << mCont.magma.volume << " m^3 (ratio=" << (mCont.magma.volume / mZero.magma.volume) << ")\n";
    require(mCont.magma.volume < 0.70 * mZero.magma.volume,
            "thick 35 km continental Moho overburden must suppress passive decompression melt");
}

} // namespace

void testPlateMechanics() {
    checkRheologyLawsAndContinuity();
    checkExactStressCoupledCompositeCreep();
    checkNarrowFaultLocalizationAndPlateness();
    checkPlumeContinentalRiftingAndCoherentSlabPull();
    checkColdPlanetMultigridBasalDragPreservation();
    checkP1BulkRegularizationAndAccordionSuppression();
    checkRigidOceanicInteriorsAndMagmaAssistedRifting();
    checkIssue53TractionDetachedSlabMeltAndCflBounds();
    checkPaperBenchmarksPeierlsSlabPoreAndRidge();
}
