// Quantitative paper-truth benchmarks for @simulation/src/rheology/ & @simulation/src/isostasy/ (Wave 1).
// Locks Hirth & Kohlstedt (2003), Gleason & Tullis (1995), Mei et al. (2010), Byerlee (1978),
// Anderson (1951), Ranalli (1995), Austin & Evans (2007), Turcotte & Schubert (2014) flexure,
// and Lachenbruch & Morgan (1990) Airy isostasy.
#include "core/fn/Exact.hpp"
#include "grid/fn/IcoGrid.hpp"
#include "grid/type/IcoGrid.hpp"
#include "isostasy/fn/FlexuralSolver.hpp"
#include "isostasy/fn/SurfaceElevation.hpp"
#include "petrology/constant/Crust.hpp"
#include "physics/constant/Earth.hpp"
#include "physics/constant/Water.hpp"
#include "planet/fn/DeepEarthContext.hpp"
#include "planet/fn/Planet.hpp"
#include "planet/fn/SurfaceContext.hpp"
#include "rheology/fn/LidStrength.hpp"
#include "tectonics/fn/ColumnLoad.hpp"
#include "tectonics/fn/ElasticThickness.hpp"
#include "tectonics/fn/SlabGeometry.hpp"

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <numbers>
#include <vector>

using namespace derivean;

namespace {

void require(bool condition, const char* message) {
    if (condition) return;
    std::cerr << "RheologyIsostasyBenchmarks failed: " << message << '\n';
    std::exit(1);
}

void requireNear(double got, double expected, double relTol, const char* label) {
    const double scale = std::max(1.0e-30, std::abs(expected));
    const double relErr = std::abs(got - expected) / scale;
    if (relErr <= relTol) return;
    std::cerr << "RheologyIsostasyBenchmarks failed [" << label << "]: got=" << got
              << " expected=" << expected << " relErr=" << relErr << " tol=" << relTol << '\n';
    std::exit(1);
}

void checkHirthKohlstedtGleasonMei() {
    // Hirth & Kohlstedt (2003) Table 1 constant-C_OH wet & dry olivine dislocation creep.
    requireNear(rheology::basalLidViscosity(), 5.2220819e19, 1.0e-4, "HK03 wet basalLidViscosity 1500K 95km");
    requireNear(rheology::lidRootViscosity(0.0), 5.6396697e21, 1.0e-4, "HK03 wet lidRootViscosity 1073.15K (800 C mid-root)");
    requireNear(rheology::lidRootViscosity(1.0), 7.8072070e22, 1.0e-4, "HK03 dry lidRootViscosity 1073.15K (800 C mid-root)");

    // Mei et al. (2010, JGR 115, B08204, Eq. 3) olivine Peierls uniaxial stress across T & strain rate.
    requireNear(rheology::peierlsUniaxialYieldPa(600.0, 1.0e-15), 1372.5902e6, 1.0e-4, "Mei10 600K 1e-15");
    requireNear(rheology::peierlsUniaxialYieldPa(800.0, 1.0e-15), 678.3320e6, 1.0e-4, "Mei10 800K 1e-15");
    requireNear(rheology::peierlsUniaxialYieldPa(873.0, 1.0e-15), 503.916e6, 1.0e-4, "Mei10 873K 1e-15");
    requireNear(rheology::peierlsUniaxialYieldPa(1000.0, 1.0e-12), 722.8431e6, 1.0e-4, "Mei10 1000K 1e-12");

    // Bug R4 lock: geometric (log-linear) 2 K interpolation matches exact Arrhenius at odd temperatures (701 K).
    const auto pOdd = rheology::prepareLidStrengthProfile(701.0, 1000.0, 0.60, 0.0, 0.0, 701.0, 1000.0, 1.0e28);
    // Exact Gleason & Tullis (1995) wet quartzite at 701 K, 1e-15 s^-1: eta = 7.5112686e21 * exp((223000/(4*R))*(1/701 - 1/700)).
    const double q701 = 7.51126861e21 * core::exact::exp((223'000.0 / (4.0 * 8.31446261815324)) * (1.0 / 701.0 - 1.0 / 700.0));
    requireNear(double(pOdd.layers.etaQuartz[0]), q701, 5.0e-4, "GT95 geometric 2K interp at odd 701 K");
}

void checkCrustalQuartzIsolationAndSymmetricPeierls() {
    // Bug R1 lock: damaged olivine Coble creep MUST NOT leak into continental felsic crust (z < crustDepth).
    const auto dmgCrust = rheology::prepareLidStrengthProfile(900.0, 40'000.0, 0.60, 0.0, 1.0, 900.0, 40'000.0, 1.0e28);
    for (int l = 0; l < 8; ++l) {
        require(dmgCrust.layers.etaDiff[size_t(l)] > 0.5e30f && dmgCrust.layers.etaDisl[size_t(l)] > 0.5e30f,
                "olivine creep must be disabled inside continental felsic crust");
        require(dmgCrust.layers.etaQuartz[size_t(l)] > 5.0e20f && dmgCrust.layers.etaQuartz[size_t(l)] < 2.0e21f,
                "damaged continental crust at 900 K stays governed by Gleason & Tullis (1995) wet quartzite (~8.9e20)");
    }

    // Bug R2 lock: Anderson faulting asymmetry MUST NOT scale pressure-independent olivine Peierls plasticity.
    // With Byerlee_ext > Peierls (~397 MPa) in all 8 layers (z >= 37.5 km at dry mu=0.60),
    // thrust and extension must yield the EXACT SAME viscosity to machine precision!
    const auto deepPlate = rheology::prepareLidStrengthProfile(800.0, 600'000.0, 0.60, 0.0, 0.0, 800.0, 0.0, 1.0e28);
    const double etaDeepThrust = rheology::lidViscosityForStrain(deepPlate, 1.0e-13, 0.0);
    const double etaDeepExt = rheology::lidViscosityForStrain(deepPlate, 1.0e-13, 1.0);
    requireNear(etaDeepExt, etaDeepThrust, 1.0e-12, "Peierls-dominated deep lithosphere is symmetric between thrust and extension");

    // Bug R5 lock: lithostatic overburden inside felsic crust uses FelsicDensity (2835), not MantleDensity (3300).
    const auto felsicTop = rheology::prepareLidStrengthProfile(300.0, 40'000.0, 0.60, 0.0, 0.0, 300.0, 40'000.0, 1.0e28);
    const auto mantleTop = rheology::prepareLidStrengthProfile(300.0, 40'000.0, 0.60, 0.0, 0.0, 300.0, 0.0, 1.0e28);
    const double z0 = 2500.0; // layer 0 center
    const double pFelsic = petrology::FelsicDensity * physics::Gravity * z0;
    const double sqrtKpLow = std::sqrt(1.0 + 0.85 * 0.85) + 0.85;
    requireNear(double(felsicTop.layers.yieldIntact[0]), 0.85 * pFelsic * sqrtKpLow, 1.0e-4, "crustal Byerlee uses FelsicDensity");
    require(felsicTop.layers.yieldIntact[0] < 0.87 * mantleTop.layers.yieldIntact[0],
            "felsic crustal overburden is ~14% lighter than mantle density");

    // Bug R3 lock: continuum plastic work rate Psi = 2 * tau_II * eps_II^p (Ranalli 1995; Gerya 2010).
    const auto plastProf = rheology::prepareLidStrengthProfile(300.0, 20'000.0, 0.60, 0.0, 0.0, 300.0, 0.0, 1.0e28);
    const double rate = 1.0e-13;
    const auto resp = rheology::lidPlasticResponse(plastProf, rate, 0.0);
    double expectedWork = 0.0;
    for (int l = 0; l < 8; ++l) {
        const double y = std::min(double(plastProf.layers.yieldIntact[size_t(l)]), double(plastProf.layers.yieldPeierls[size_t(l)]));
        const double ex = std::max(0.0, rate - y / (2.0 * double(plastProf.meta.localMaxViscosity)));
        expectedWork += 2.0 * y * ex / 8.0;
    }
    requireNear(resp.plasticWorkWm3, expectedWork, 1.0e-4, "Continuum plastic work Psi = 2 * tau_II * eps_II^p");

    // Bug R5 lock: Bercovici & Ricard (2014) / Austin & Evans (2007) Eq. 4 nonlinear paleowattmeter
    // equilibrium D_eq = ln(r_d0/r_h0)/(5 ln 100) and exact closed-form Zener-pinned healing x(t)=(x0^4 + 4 L r_h0 dt)^(1/4).
    const double rHeal0 = rheology::lidDamageRecoveryPerYear(288.0, 1500.0);
    const double L = std::log(100.0);
    const auto zeroWorkProfile = rheology::prepareLidStrengthProfile(288.0, 80'000.0, 0.16, 0.0, 0.90, 1500.0, 0.0, 1.5e24);
    const auto healStep = rheology::lidDamageEvolution(zeroWorkProfile, 0.0, 0.5, 288.0, 1500.0, 0.90, 1.0e5);
    const double x0 = std::exp(-L * 0.90);
    const double xExpected = std::min(1.0, std::pow(std::pow(x0, 4.0) + 4.0 * L * rHeal0 * 1.0e5, 0.25));
    const double dExpected = -std::log(xExpected) / L;
    requireNear(healStep.nextDamage, dExpected, 1.0e-6, "Bercovici & Ricard (2014) exact nonlinear q=4 Zener healing integral");
    // Rapid healing from high damage with tiny nonzero plastic work must match analytical rDmg0=0 without Newton lag.
    const auto tinyWorkStep = rheology::lidDamageEvolution(zeroWorkProfile, 1.0e-18, 0.5, 288.0, 1500.0, 0.90, 1.0e5);
    requireNear(tinyWorkStep.nextDamage, dExpected, 5.0e-3,
                "Rapid Zener healing in y=x^4 formulation has zero transient Newton lag as rDmg0 -> 0+");
    // Wave 7 lock: radius-consistent Hiraga (2010) / Bercovici & Ricard (2014) healing at olivine BDT
    // core T_core = 839 K (566 C) keeps intact plate interiors at D_eq == 0 while sustaining active
    // oceanic rift recrystallization and annealing Venus >5,000x faster into a stagnant lid.
    const double rHealVenus = rheology::lidDamageRecoveryPerYear(735.0, 1500.0);
    require(rHeal0 > 1.0 / 1.0e8 && rHeal0 < 1.0 / 5.0e7,
            "Hiraga (2010) / Bercovici & Ricard (2014) radius-consistent core healing rate at 839 K (~56.5 Myr intact)");
    require(rHealVenus > 5.0e3 * rHeal0,
            "Bercovici & Ricard (2014): Venusian surface temperature (735 K) heals >5,000x faster than Earth");
    const double l5RiftStrainS = 0.05 / (223'160.0 * 31'557'600.0);
    const auto activeRiftProf = rheology::prepareLidStrengthProfile(288.0, 50'000.0, 0.41, 0.0, 0.20, 1500.0, 0.0, 1.5e24);
    const double dEqActiveRift = rheology::lidDamageEvolution(activeRiftProf, l5RiftStrainS, 1.0, 288.0, 1500.0, 0.20, 1.0e6).equilibrium;
    require(dEqActiveRift > 0.16 && dEqActiveRift < 0.50,
            "Bercovici & Ricard (2014) / Austin & Evans (2007): active 50 km L5 oceanic rift reaches D_eq in (0.16, 0.50)");
}

void checkSphericalFlexureAndFreeEdgeBC() {
    // Turcotte & Schubert (2014) §3.16 / Watts (2001): spherical harmonic flexural compensation C(l)
    // and broken-plate free-edge BC (M = 0 vs continuous plate).
    const auto g = grid::makeIcoGrid(4); // 2562 cells (~446 km spacing), fast < 0.05 s
    const int n = g.cells;
    isostasy::FlexWorkspace ws;
    const double te = 50'000.0;
    const double dFlex = tectonics::lithosphericFlexuralRigidity(te);
    requireNear(dFlex, 7.77777778e23, 1.0e-6, "TS14 flexural rigidity Te=50 km");
    const double rhoM = petrology::AsthenosphereDensity;
    const double rNorm = dFlex / (rhoM * physics::Gravity);
    const std::vector<double> kAir(size_t(n), 1.0);
    const std::vector<double> rig(size_t(n), rNorm);

    // 1. Spherical harmonic P_l(cos theta) compensation factor C(l) = 1 / (1 + R_norm * (l(l+1)/R_p^2)^2).
    // Test l = 8 (well resolved on L4): exact Legendre P_8(z).
    auto legendreP = [](int l, double z) {
        double p0 = 1.0, p1 = z;
        for (int k = 2; k <= l; ++k) {
            const double pk = ((2 * k - 1) * z * p1 - (k - 1) * p0) / k;
            p0 = p1; p1 = pk;
        }
        return l == 0 ? p0 : p1;
    };
    for (int l : {6, 10}) {
        std::vector<double> rhs(size_t(n), 0.0), sol(size_t(n), 0.0);
        for (int i = 0; i < n; ++i) rhs[size_t(i)] = 1000.0 * legendreP(l, g.centre[size_t(i)].z);
        isostasy::solveFlexuralPlate(g, ws, sol, rhs, kAir, rig, {}, false, nullptr);
        const double k2 = double(l) * double(l + 1) / (6'371'000.0 * 6'371'000.0);
        const double expectedC = 1.0 / (1.0 + rNorm * k2 * k2);
        double num = 0.0, den = 0.0;
        for (int i = 0; i < n; ++i) {
            num += g.area[size_t(i)] * sol[size_t(i)] * rhs[size_t(i)];
            den += g.area[size_t(i)] * rhs[size_t(i)] * rhs[size_t(i)];
        }
        requireNear(num / den, expectedC, 3.0e-2, "TS14 spherical harmonic flexural compensation C(l)");
    }

    // 2. Broken-plate free-edge BC (M = 0) along equator z = 0 with line load on northern edge cells:
    //    deflection must be significantly deeper (>1.5x) than unbroken continuous plate AND conserve vertical force!
    std::vector<uint8_t> broken(g.edges.size(), 0);
    std::vector<double> rhs(size_t(n), 0.0);
    double totalLoad = 0.0;
    for (size_t e = 0; e < g.edges.size(); ++e) {
        const int a = g.edges[e].left, b = g.edges[e].right;
        if ((g.centre[size_t(a)].z >= 0.0) != (g.centre[size_t(b)].z >= 0.0)) {
            broken[e] = 1;
            const int north = g.centre[size_t(a)].z >= 0.0 ? a : b;
            rhs[size_t(north)] = -1000.0;
        }
    }
    for (int i = 0; i < n; ++i) totalLoad += g.area[size_t(i)] * rhs[size_t(i)];
    const std::vector<double> stiffRig(size_t(n), rNorm * 4096.0); // alpha ~ 800 km (~1.8 dx on L4) for multi-cell flexural regime
    std::vector<double> solContinuous(size_t(n), 0.0), solFreeEdge(size_t(n), 0.0);
    isostasy::solveFlexuralPlate(g, ws, solContinuous, rhs, kAir, stiffRig, {}, false, nullptr);
    isostasy::solveFlexuralPlate(g, ws, solFreeEdge, rhs, kAir, stiffRig, broken, true, nullptr);
    double minCont = 0.0, minFree = 0.0, forceFree = 0.0, southMaxAbs = 0.0;
    for (int i = 0; i < n; ++i) {
        minCont = std::min(minCont, solContinuous[size_t(i)]);
        minFree = std::min(minFree, solFreeEdge[size_t(i)]);
        forceFree += g.area[size_t(i)] * kAir[size_t(i)] * solFreeEdge[size_t(i)];
        if (g.centre[size_t(i)].z < 0.0) southMaxAbs = std::max(southMaxAbs, std::abs(solFreeEdge[size_t(i)]));
    }
    require(minFree < 1.50 * minCont, "broken-plate free-edge (M=0) trench is >1.5x deeper than continuous plate");
    requireNear(forceFree, totalLoad, 1.0e-5, "broken-plate free-edge preserves exact vertical force balance");
    require(southMaxAbs < 1.0e-3, "broken equator decouples southern plate from northern load (< 1 mm on 1 km load)");
}

void checkAiryIsostasyBenchmarks() {
    // Lachenbruch & Morgan (1990) Eq. 12 freeboard datum & exact Airy elevations.
    requireNear(tectonics::ReferenceDatum, -2165.156250, 1.0e-7, "LM90 Eq. 12 ReferenceDatum");
    auto p = planet::evolvePlanet(42, 0.0, grid::PlanetaryGridSpec::fromLevels(1, 1, 3));
    const size_t n = size_t(p.grid->cells);
    p.crust.magmaShare.assign(n, 0.0f);
    p.crust.felsic.assign(n, 0.0);
    p.crust.basalt.assign(n, 0.0);
    p.crust.sediment.assign(n, 0.0);
    p.crust.basaltSediment.assign(n, 0.0);
    p.crust.cratonKeel.assign(n, 0.0f);
    p.crust.alteredCrust.assign(n, {});
    p.crust.magmaticCrust.assign(n, {});
    p.lid.solidLid.assign(n, 0.0f);
    p.state.mantlePotentialKelvin = 1500.0;
    p.climate.surfaceKelvin = 288.0;
    p.state.surfaceThermalResponse = 0.0;
    std::fill(p.mantle.temp.begin(), p.mantle.temp.end(), 0.0f);

    // 1. Zero-age 7.1 km basaltic mid-ocean ridge under seaLevel = 0 floats at exact -2500.000 m.
    p.crust.basalt[0] = 7'100.0 * p.grid->area[0];
    const auto ridgeLoad = tectonics::columnLoadAt(planet::planetColumnLoadView(p), 0);
    const double ridgeElev = (tectonics::ReferenceDatum + ridgeLoad.airyM)
        / (1.0 - physics::SeawaterDensity / petrology::AsthenosphereDensity);
    requireNear(ridgeElev, -2500.0, 1.0e-6, "LM90 zero-age 7.1 km ridge depth -2500 m");

    // 2. 35 km subaerial felsic crust (zero mantle root) floats at exact +1827.03125 m.
    p.crust.basalt[0] = 0.0;
    p.crust.felsic[0] = 35'000.0 * p.grid->area[0];
    const auto contLoad = tectonics::columnLoadAt(planet::planetColumnLoadView(p), 0);
    requireNear(tectonics::ReferenceDatum + contLoad.airyM, 1827.031250, 1.0e-6, "Airy 35 km felsic elevation");

    // 3. External-audit P2 #7 lock: vertical trench load conserves exact integrated force sum(A_i k_i dw_i)
    //    across LODs (L4 vs L5) with zero area-dependent nodal tanh distortion, capping per-edge at MaxNetSlabPullNPerM.
    const auto runTrenchIntegral = [](int level, double fixedForceN, bool saturate) {
        auto pl = planet::evolvePlanet(42, 0.0, grid::PlanetaryGridSpec::fromLevels(level, level, level <= 5 ? level + 2 : (level == 6 ? 7 : level)));
        const size_t nc = size_t(pl.grid->cells);
        pl.state.surfaceThermalResponse = 0.0;
        pl.state.lithosphereM = 85'000.0;
        pl.climate.surfaceKelvin = 288.0;
        pl.ocean.surfaceWater = 0.0;
        pl.crust.magmaShare.assign(nc, 0.0f);
        pl.crust.felsic.assign(nc, 0.0);
        pl.crust.basalt.assign(nc, 0.0);
        for (size_t i = 0; i < nc; ++i) pl.crust.basalt[i] = 7'100.0 * pl.grid->area[i];
        pl.crust.sediment.assign(nc, 0.0);
        pl.crust.basaltSediment.assign(nc, 0.0);
        pl.crust.alteredCrust.assign(nc, {});
        pl.crust.magmaticCrust.assign(nc, {});
        pl.mantleTemp.assign(nc, 0.0f);
        pl.lid.solidLid.assign(nc, 85'000.0f);
        isostasy::updateElevation(planet::planetElevationContext(pl));
        const std::vector<float> baseElev = pl.topography.elevation;
        const int edge0 = pl.grid->cellEdges[0][0];
        const double edgeLen = pl.grid->edges[size_t(edge0)].length;
        pl.tectonics.slabPullMass.assign(nc, {});
        pl.tectonics.slabPullMass[0][0] = saturate
            ? (1.0e16 * edgeLen)
            : (fixedForceN / (tectonics::SlabStressGuideEfficiency * physics::Gravity));
        isostasy::updateElevation(planet::planetElevationContext(pl));
        double integratedForceN = 0.0;
        for (size_t i = 0; i < nc; ++i)
            integratedForceN += pl.grid->area[i] * (double(baseElev[i]) - double(pl.topography.elevation[i]))
                * petrology::AsthenosphereDensity * physics::Gravity;
        return std::pair{integratedForceN, tectonics::MaxNetSlabPullNPerM * edgeLen * petrology::SlabDescent};
    };
    constexpr double FixedPointForceN = 6.0e17; // below MaxNetSlabPullNPerM * edgeLen on both L4 and L5
    const double expectedVertN = FixedPointForceN * petrology::SlabDescent;
    const auto [fL4, capL4] = runTrenchIntegral(4, FixedPointForceN, false);
    const auto [fL5, capL5] = runTrenchIntegral(5, FixedPointForceN, false);
    requireNear(fL4, expectedVertN, 1.0e-2, "L4 trench vertical force integral matches dip-projected F*sin(dip)");
    requireNear(fL5, expectedVertN, 1.0e-2, "L5 trench vertical force integral matches dip-projected F*sin(dip)");
    requireNear(fL5, fL4, 1.0e-2, "trench vertical force integral is LOD-invariant between L4 and L5");
    const auto [fSatL5, capSatL5] = runTrenchIntegral(5, 0.0, true);
    requireNear(fSatL5, capSatL5, 1.0e-2, "saturated trench edge caps strictly at MaxNetSlabPullNPerM * edgeLen * sin(dip)");

    // Multi-edge trench junction on cell 0 (all 5/6 edges saturated) caps at effective cell
    // diameter 2*sqrt(A/pi) rather than summing deg * edgeLen.
    {
        auto plM = planet::evolvePlanet(42, 0.0, grid::PlanetaryGridSpec::fromLevels(4, 4, 6));
        const size_t nc = size_t(plM.grid->cells);
        plM.state.surfaceThermalResponse = 0.0;
        plM.state.lithosphereM = 85'000.0;
        plM.climate.surfaceKelvin = 288.0;
        plM.ocean.surfaceWater = 0.0;
        plM.crust.magmaShare.assign(nc, 0.0f);
        plM.crust.felsic.assign(nc, 0.0);
        plM.crust.basalt.assign(nc, 0.0);
        for (size_t i = 0; i < nc; ++i) plM.crust.basalt[i] = 7'100.0 * plM.grid->area[i];
        plM.crust.sediment.assign(nc, 0.0);
        plM.crust.basaltSediment.assign(nc, 0.0);
        plM.crust.alteredCrust.assign(nc, {});
        plM.crust.magmaticCrust.assign(nc, {});
        plM.mantleTemp.assign(nc, 0.0f);
        plM.lid.solidLid.assign(nc, 85'000.0f);
        isostasy::updateElevation(planet::planetElevationContext(plM));
        const std::vector<float> baseM = plM.topography.elevation;
        plM.tectonics.slabPullMass.assign(nc, {});
        for (uint8_t k = 0; k < plM.grid->degree[0]; ++k)
            plM.tectonics.slabPullMass[0][k] = 1.0e16 * plM.grid->edges[size_t(plM.grid->cellEdges[0][k])].length;
        isostasy::updateElevation(planet::planetElevationContext(plM));
        double sumForceM = 0.0;
        for (size_t i = 0; i < nc; ++i)
            sumForceM += plM.grid->area[i] * (double(baseM[i]) - double(plM.topography.elevation[i]))
                * petrology::AsthenosphereDensity * physics::Gravity;
        const double cellCapN = tectonics::MaxNetSlabPullNPerM * petrology::SlabDescent
            * (2.0 * std::sqrt(plM.grid->area[0] / std::numbers::pi));
        requireNear(sumForceM, cellCapN, 1.0e-2,
                    "multi-edge saturated trench cell caps at 2*sqrt(A/pi) effective trench diameter");
    }

    // 4. Wave 5 Block B lock: depth-integrated 3-pt Gauss-Legendre basalt density keeps upper 39 km
    //    gabbro at 2990 kg/m^3 instead of compressing the entire 100 km column to 3420 kg/m^3 eclogite.
    p.crust.felsic[0] = 0.0;
    p.crust.basalt[0] = 100'000.0 * p.grid->area[0];
    p.lid.solidLid[0] = 120'000.0f;
    const auto thickBasLoad = tectonics::columnLoadAt(planet::planetColumnLoadView(p), 0);
    // Upper ~39% is below 1.15 GPa gabbro onset (2990 kg/m^3), so mean effective density must stay well below pure eclogite (3420 kg/m^3).
    require(thickBasLoad.basaltDensityKgM3 > 3050.0 && thickBasLoad.basaltDensityKgM3 < 3320.0,
            "3-pt Gauss-Legendre basalt density keeps shallow gabbro uncompressed in 100 km mafic columns");
}

} // namespace

void testRheologyIsostasyBenchmarks() {
    checkHirthKohlstedtGleasonMei();
    checkCrustalQuartzIsolationAndSymmetricPeierls();
    checkSphericalFlexureAndFreeEdgeBC();
    checkAiryIsostasyBenchmarks();
    std::cout << "  [Papers] RheologyIsostasyBenchmarks PASS (HK03, GT95, Mei10, Byerlee78, Anderson51, Ranalli95, TS14 Flexure+FreeEdge, LM90 Airy)\n";
}
