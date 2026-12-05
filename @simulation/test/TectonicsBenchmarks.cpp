// Quantitative paper-truth benchmarks for @simulation/src/tectonics/ (Wave 1).
// Locks Cloos (1993), Jaupart & Mareschal (2015), Schutt & Lesher (2006), Watts (2001),
// Wu et al. (2008), Conrad & Molnar (1997), Athy sediment scraping parity, and megathrust symmetry.
#include "carbon/fn/Carbon.hpp"
#include "core/fn/Exact.hpp"
#include "grid/fn/IcoGrid.hpp"
#include "grid/type/IcoGrid.hpp"
#include "magmatism/fn/MeltSupply.hpp"
#include "mantle/constant/Mantle.hpp"
#include "mantle/fn/SilicateThermal.hpp"
#include "petrology/constant/Crust.hpp"
#include "petrology/constant/Silicate.hpp"
#include "petrology/fn/FelsicChannelProfile.hpp"
#include "petrology/fn/SedimentCompaction.hpp"
#include "physics/constant/Earth.hpp"
#include "physics/constant/Water.hpp"
#include "planet/fn/DeepEarthContext.hpp"
#include "planet/fn/Planet.hpp"
#include "planet/fn/PlanetWater.hpp"
#include "planet/fn/SurfaceContext.hpp"
#include "rheology/fn/LidMomentum.hpp"
#include "rheology/fn/LidStrength.hpp"
#include "rheology/type/LidMomentumState.hpp"
#include "tectonics/fn/BasinSubsidence.hpp"
#include "tectonics/fn/ColumnLoad.hpp"
#include "tectonics/fn/Crust.hpp"
#include "tectonics/fn/CrustCut.hpp"
#include "tectonics/fn/ElasticThickness.hpp"
#include "tectonics/fn/LidCooling.hpp"
#include "tectonics/fn/SlabGeometry.hpp"
#include "tectonics/fn/SlabPath.hpp"
#include "tectonics/fn/Subduction.hpp"

#include <cmath>
#include <cstdlib>
#include <iostream>
#include <numbers>
#include <vector>

using namespace derivean;

namespace {

void require(bool condition, const char* message) {
    if (condition) return;
    std::cerr << "TectonicsBenchmarks failed: " << message << '\n';
    std::exit(1);
}

void requireNear(double got, double expected, double relTol, const char* label) {
    const double scale = std::max(1.0e-30, std::abs(expected));
    const double relErr = std::abs(got - expected) / scale;
    if (relErr <= relTol) return;
    std::cerr << "TectonicsBenchmarks failed [" << label << "]: got=" << got
              << " expected=" << expected << " relErr=" << relErr << " tol=" << relTol << '\n';
    std::exit(1);
}

void checkCloosGeothermAndSchuttLesher() {
    // Bug T1 lock: Cloos (1993) Fig. 6 mass-conserving basalt -> eclogite jam thickness (12,979.2 m at dT=1212 K).
    requireNear(tectonics::continentalJamThicknessM(1212.0), 12'979.16, 5.0e-4, "Cloos93 mass-conserving jam thickness");

    // Jaupart & Mareschal (2015) two-layer steady conductive + radiogenic geotherm & exact inverse.
    const double tMohoCraton = tectonics::conductiveGeothermAt(41'500.0, 200'000.0, 41'500.0, 288.0, 1500.0, 0.42e-6);
    requireNear(tMohoCraton, 722.86, 5.0e-4, "JM15 craton Moho T");
    const double z600Craton = tectonics::crustalIsothermDepthM(600.0, 200'000.0, 41'500.0, 288.0, 1500.0, 0.42e-6);
    const double z800Craton = tectonics::crustalIsothermDepthM(800.0, 200'000.0, 41'500.0, 288.0, 1500.0, 0.42e-6);
    requireNear(z600Craton, 26'290.0, 1.0e-3, "JM15 craton z600");
    requireNear(z800Craton, 57'230.0, 1.0e-3, "JM15 craton z800");
    requireNear(tectonics::conductiveGeothermAt(z800Craton, 200'000.0, 41'500.0, 288.0, 1500.0, 0.42e-6),
                800.0, 1.0e-6, "JM15 geotherm/isotherm exact inverse");

    const double tMohoBelt = tectonics::conductiveGeothermAt(41'500.0, 120'000.0, 41'500.0, 288.0, 1500.0, 1.05e-6);
    requireNear(tMohoBelt, 1024.26, 5.0e-4, "JM15 mobile belt Moho T");

    // Schutt & Lesher (2006) §5.1 [20] depleted peridotite compositional density anomaly (F = 30%).
    requireNear(tectonics::mantleRootDensityAnomalyKgM3(30.0, 2.0e9), -32.52, 2.0e-3, "SL06 30% depletion 2 GPa");
    requireNear(tectonics::mantleRootDensityAnomalyKgM3(30.0, 4.0e9), -37.84, 2.0e-3, "SL06 30% depletion 4 GPa");
    requireNear(tectonics::mantleRootDensityAnomalyKgM3(30.0, 6.0e9), -42.7335, 1.0e-4, "SL06 30% depletion 6 GPa");
}

void checkSlabGeometryFlexureAndRT() {
    // Wu et al. (2008) trench-hinge circular bend radius R = max(100 km, H_arc / (1 - cos(dip))).
    requireNear(tectonics::slabBendRadiusM(petrology::SlabDefaultDipRad), 1'182'844.0, 1.0e-3, "Wu08 R_bend(23.73 deg)");
    requireNear(tectonics::slabBendRadiusM(std::numbers::pi * 0.25), 341'421.0, 1.0e-3, "Wu08 R_bend(45 deg)");
    requireNear(tectonics::slabBendRadiusM(72.0 * std::numbers::pi / 180.0), 144'721.0, 1.0e-3, "Wu08 R_bend(72 deg)");
    requireNear(tectonics::slabBendRadiusM(), tectonics::slabBendRadiusM(petrology::SlabDefaultDipRad),
                1.0e-12, "Default dip overload matches SlabDefaultDipRad");

    // Watts (2001) Eq. 3.16 / Turcotte & Schubert (2014) Eq. 3.128 outer-rise flexural half-wavelength pi*alpha.
    requireNear(tectonics::outerRiseFlexuralHalfWaveM(20'000.0), 171'696.0, 1.0e-3, "Watts01 outer-rise Te=20 km");
    requireNear(tectonics::outerRiseFlexuralHalfWaveM(40'000.0), 288'758.0, 1.0e-3, "Watts01 outer-rise Te=40 km");
    requireNear(tectonics::outerRiseFlexuralHalfWaveM(50'000.0), 341'363.0, 1.0e-3, "Watts01 outer-rise Te=50 km");

    // Conrad & Molnar (1997) Eq. 61 Rayleigh-Taylor unstable root critical thickness (Ra_c = 100).
    // Verify a thick unstable bare root thins toward critical thickness while a sub-critical root stays intact.
    const double bareCrit20 = 20'405.0; // eta = 1e20 Pa s, dT = 1212 K
    const double afterSub = tectonics::unstableLidAfter(15'000.0, 0.0, 1212.0, 1.0e20, 1.0e14);
    const double afterSuper = tectonics::unstableLidAfter(80'000.0, 0.0, 1212.0, 1.0e20, 1.0e15);
    requireNear(afterSub, 15'000.0, 1.0e-9, "CM97 sub-critical root does not drip");
    require(afterSuper < 50'000.0 && afterSuper >= bareCrit20 * 0.99,
            "CM97 super-critical root drips toward ~20.4 km critical thickness");
}

void checkAthySedimentScrapingAndMegathrustSymmetry() {
    // Bug T3 lock: ColumnLoad stores exact Athy-compacted sedimentExcessKgM2 so 100% scraping leaves 0 phantom buoyancy.
    auto p = planet::evolvePlanet(42, 0.0, grid::PlanetaryGridSpec::fromLevels(1, 1, 3));
    const size_t n = size_t(p.grid->cells);
    p.crust.magmaShare.assign(n, 0.0f);
    p.crust.felsic.assign(n, 0.0);
    p.crust.basalt.assign(n, 7'100.0 * p.grid->area[0]);
    p.crust.sediment.assign(n, 0.0);
    p.crust.basaltSediment.assign(n, 0.0);
    p.crust.alteredCrust.assign(n, {});
    p.crust.magmaticCrust.assign(n, {});
    p.lid.solidLid.assign(n, 95'000.0f);
    p.state.mantlePotentialKelvin = 1500.0;
    p.climate.surfaceKelvin = 288.0;
    p.state.surfaceThermalResponse = 0.0;
    std::fill(p.mantle.temp.begin(), p.mantle.temp.end(), 0.0f);

    p.crust.sediment[0] = 2'000.0 * p.grid->area[0];
    const auto sedLoad = tectonics::subductionColumnAt(planet::planetColumnLoadView(p), 0, 95'000.0);
    const double scrapedExcess = sedLoad.sinking.excessKgM2 - sedLoad.sinking.sedimentExcessKgM2;
    const double basaltPlusRoot = 7'100.0 * (petrology::BasaltDensity - petrology::MantleDensity)
        + sedLoad.sinking.thermalExcessKgM2;
    require(sedLoad.sinking.sedimentExcessKgM2 < -2.0e6, "2 km sandstone has strong Athy-compacted buoyancy");
    requireNear(scrapedExcess, basaltPlusRoot, 1.0e-10,
                "100% Athy sediment scraping leaves exact zero phantom buoyancy");

    // Bug T4 lock: detectStepMegathrustRupture must be symmetric to edge.left vs edge.right orientation.
    auto pA = planet::evolvePlanet(42, 0.0, grid::PlanetaryGridSpec::fromLevels(2, 2, 4));
    auto pB = pA;
    const auto& g = *pA.grid;
    const int eIdx = 0;
    const int cL = g.edges[size_t(eIdx)].left, cR = g.edges[size_t(eIdx)].right;
    pA.lid.solidLid.assign(size_t(g.cells), 20'000.0f);
    pB.lid.solidLid.assign(size_t(g.cells), 20'000.0f);
    pA.lid.solidLid[size_t(cL)] = 95'000.0f; // thick plate on edge.left
    pB.lid.solidLid[size_t(cR)] = 95'000.0f; // thick plate on edge.right
    pA.lid.velocity.assign(size_t(g.cells), {});
    pB.lid.velocity.assign(size_t(g.cells), {});
    pA.lid.velocity[size_t(cL)] = g.edges[size_t(eIdx)].normal * 0.10;
    pB.lid.velocity[size_t(cL)] = g.edges[size_t(eIdx)].normal * 0.10;
    std::vector<double> slip(g.edges.size(), 0.0);
    slip[size_t(eIdx)] = 1000.0;
    const auto qA = tectonics::detectStepMegathrustRupture(&g, pA.lid, 95'000.0, 1.0e8, true, slip, nullptr);
    const auto qB = tectonics::detectStepMegathrustRupture(&g, pB.lid, 95'000.0, 1.0e8, true, slip, nullptr);
    require(qA.has_value() && qB.has_value(), "10 cm/yr 95 km subduction triggers >= Mw 8.3 megathrust");
    requireNear(qA->momentMagnitudeMw, qB->momentMagnitudeMw, 1.0e-12, "Megathrust Mw symmetric to edge.left/edge.right");

    // Wave 4 coupled-physics locks:
    // 1. Exact Byerlee-Anderson plastic hinge bending force (0.06322 * rho_m * g * Te^3 / R) & 35 km megathrust without 25x double-weakening.
    constexpr double Dip45 = std::numbers::pi / 4.0;
    const double r45 = tectonics::slabBendRadiusM(Dip45);
    const double fBend40 = tectonics::slabBendingForceNPerM(40'000.0, 95'000.0, Dip45);
    const double expectedMp = 0.0632245 * petrology::MantleDensity * physics::Gravity * 40'000.0 * 40'000.0 * 40'000.0;
    requireNear(fBend40, expectedMp / r45, 1.0e-3, "Exact Byerlee-Anderson plastic hinge force M_p/R at Te=40 km, 45 deg");
    const double hinge45 = tectonics::slabHingeResistanceNPerM(40'000.0, 95'000.0, Dip45);
    const double expectedMega45 = rheology::MegathrustShearStressPa * (35'000.0 / std::sin(Dip45));
    requireNear(hinge45, expectedMega45, 1.0e-6, "35 km seismogenic megathrust resistance at 15 MPa (Gao & Wang 2014)");
    requireNear(tectonics::activeSlabPullThresholdKgPerM(40'000.0, 95'000.0, Dip45),
                hinge45 / (physics::Gravity * std::sin(Dip45)), 1.0e-9,
                "activeSlabPullThresholdKgPerM has zero MinFaultFriction double-weakening");

    // 2. Exact step-size-invariant LidCooling integral (H = 2 * sqrt(kappa * t) for zero mantleHeat, eliminating -29.3% BE error).
    auto pCool1 = planet::evolvePlanet(42, 0.0, grid::PlanetaryGridSpec::fromLevels(1, 1, 3));
    pCool1.state.magmaOceanClosed = true;
    pCool1.lid.solidLid.assign(size_t(pCool1.grid->cells), 0.0f);
    pCool1.crust.primordialMafic.assign(size_t(pCool1.grid->cells), 0.0);
    auto pCool10 = pCool1;
    const double dt10MyrSec = 10.0e6 * 31'557'600.0;
    const auto view1 = planet::planetLidStepView(pCool1);
    tectonics::stepLid(view1, 0, 288.0, 0.0, dt10MyrSec, 1500.0, 0.0);
    const auto view10 = planet::planetLidStepView(pCool10);
    for (int s = 0; s < 10; ++s) tectonics::stepLid(view10, 0, 288.0, 0.0, 0.1 * dt10MyrSec, 1500.0, 0.0);
    const double kappaLid = petrology::SilicateConductivity / (petrology::MantleDensity * petrology::SilicateHeatCapacity);
    requireNear(double(pCool1.lid.solidLid[0]), 2.0 * std::sqrt(kappaLid * dt10MyrSec), 1.0e-4,
                "stepLid 1-step exact conductive integral H = 2 sqrt(kappa t) at 10 Myr (34.65 km)");
    requireNear(double(pCool1.lid.solidLid[0]), double(pCool10.lid.solidLid[0]), 1.0e-5,
                "stepLid is step-size invariant between 1 step and 10 substeps");

    // 2b. LidCooling analytical-integral edge cases: tiny tau from H=0 (no Newton stall), extreme
    //     plume erosion (w0 >> 1, tau ~ w0), and tiny positive mantleHeat (no Inf*0 = NaN).
    auto pTiny = pCool1;
    pTiny.lid.solidLid[0] = 0.0f;
    // With flux 0.03 W/m^2 (hEq ~ 121 km) and dt = 100 yr (tau ~ 2.4e-7), H must match sqrt(2*c*dt) within 1%.
    const double dt100YrSec = 100.0 * 31'557'600.0;
    tectonics::stepLid(planet::planetLidStepView(pTiny), 0, 288.0, 0.03 * dt100YrSec, dt100YrSec, 1500.0, 0.0);
    const double exactTiny = 2.0 * std::sqrt(kappaLid * dt100YrSec);
    requireNear(double(pTiny.lid.solidLid[0]), exactTiny, 5.0e-3,
                "stepLid tiny tau from H=0 avoids quadratic-minimum Newton stall");
    auto pInf = pCool1;
    pInf.lid.solidLid[0] = 50'000.0f;
    tectonics::stepLid(planet::planetLidStepView(pInf), 0, 288.0, 1.0e-300, dt100YrSec, 1500.0, 0.0);
    require(std::isfinite(pInf.lid.solidLid[0]) && pInf.lid.solidLid[0] > 50'000.0f,
            "stepLid tiny positive mantleHeat never overflows hEq into NaN");
    auto pErode1 = pCool1;
    pErode1.lid.solidLid[0] = 200'000.0f;
    auto pErode10 = pErode1;
    const double dtErodeSec = 1.0e6 * 31'557'600.0;
    const double highFlux = 20.0; // W/m^2 -> hEq ~ 182 m, w0 ~ 1097, tau ~ 2450
    tectonics::stepLid(planet::planetLidStepView(pErode1), 0, 288.0, highFlux * dtErodeSec, dtErodeSec, 1500.0, 0.0);
    for (int s = 0; s < 10; ++s)
        tectonics::stepLid(planet::planetLidStepView(pErode10), 0, 288.0, highFlux * 0.1 * dtErodeSec, 0.1 * dtErodeSec, 1500.0, 0.0);
    requireNear(double(pErode1.lid.solidLid[0]), double(pErode10.lid.solidLid[0]), 1.0e-3,
                "stepLid extreme plume thinning (w0 >> 1) is step-size invariant with zero Newton stall");

    // 2c. SlabDynamics stiff-slab dynamic dip fixed point (no 2-cycle oscillation or lagged rollback).
    const tectonics::SlabDynamicsInput stiffSlab{
        .donorLidM = 95'000.0,
        .donorIntactTeM = 65'000.0,
        .donorExcessKgM2 = 3.0e12 / (physics::Gravity * mantle::MantleUpperLayerDepthM),
        .overridingTrenchwardMPerYr = -0.02,
        .convergenceMPerYr = 0.03,
        .mantleViscRatio = 0.05,
    };
    const auto stiffDyn = tectonics::computeSlabDynamics(stiffSlab);
    const double stiffNet = std::max(0.0, 3.0e12 - tectonics::slabBendingForceNPerM(65'000.0, 95'000.0, stiffDyn.dipRad));
    const double stiffEtaUm = mantle::UpperMantleRefViscosity * 0.05;
    const double stiffRefV = mantle::ReferenceMantleSpeedMPerYear / std::cbrt(0.05 * 0.05);
    const double stiffVh = std::max(0.5 * stiffRefV, std::max(stiffRefV, 0.03) - 0.02);
    const double stiffVz = (stiffNet * 31'557'600.0) / (4.0 * std::numbers::pi * stiffEtaUm);
    const double stiffTarget = std::clamp(std::atan2(stiffVz, stiffVh), petrology::SlabMinDipRad, petrology::SlabMaxDipRad);
    require(std::abs(stiffDyn.dipRad - stiffTarget) < 1.0e-6,
            "computeSlabDynamics converges to exact self-consistent dynamic dip even for stiff slabs in warm mantle");

    // 2d. ColumnLoad straddling mafic layer thermal contraction & cratonic thermalExcessKgM2 depletion offset.
    auto pStrad = planet::evolvePlanet(42, 0.0, grid::PlanetaryGridSpec::fromLevels(1, 1, 3));
    const size_t ns = size_t(pStrad.grid->cells);
    const double a0 = pStrad.grid->area[0];
    pStrad.crust.magmaShare.assign(ns, 0.0f);
    pStrad.crust.felsic.assign(ns, 0.0);
    pStrad.crust.basalt.assign(ns, 0.0);
    pStrad.crust.sediment.assign(ns, 0.0);
    pStrad.crust.basaltSediment.assign(ns, 0.0);
    pStrad.crust.cratonKeel.assign(ns, 0.0f);
    pStrad.crust.alteredCrust.assign(ns, {});
    pStrad.crust.magmaticCrust.assign(ns, {});
    pStrad.state.mantlePotentialKelvin = 1500.0;
    pStrad.climate.surfaceKelvin = 288.0;
    pStrad.state.surfaceThermalResponse = 0.0;
    std::fill(pStrad.mantle.temp.begin(), pStrad.mantle.temp.end(), 0.0f);
    // Straddling basalt: felsic = 15 km, basalt = 10 km (base = 25 km), lid = 20 km -> attached = 5 km at mid = 17.5 km.
    pStrad.crust.felsic[0] = 15'000.0 * a0;
    pStrad.crust.basalt[0] = 10'000.0 * a0;
    pStrad.lid.solidLid[0] = 20'000.0f;
    const auto stradLoad = tectonics::columnLoadAt(planet::planetColumnLoadView(pStrad), 0);
    require(stradLoad.sinking.thermalExcessKgM2 > 0.0,
            "ColumnLoad addMaficThermal computes midpoint inside lid for straddling basalt layers");
    pStrad.crust.basalt[0] = 0.0;
    pStrad.crust.felsic[0] = 35'000.0 * a0;
    pStrad.lid.solidLid[0] = 200'000.0f;
    const auto noKeel = tectonics::columnLoadAt(planet::planetColumnLoadView(pStrad), 0);
    pStrad.crust.cratonKeel[0] = 1.0f;
    const auto withKeel = tectonics::columnLoadAt(planet::planetColumnLoadView(pStrad), 0);
    require(withKeel.sinking.thermalExcessKgM2 < noKeel.sinking.thermalExcessKgM2,
            "ColumnLoad sinking.thermalExcessKgM2 subtracts cratonic depletion offset");

    // 2e. External-audit P2 #4 lock: SubductionIntake uses Athy-compacted saturated sediment height
    //     and overburden (matching ColumnLoad bit-exact), never uncompacted solid height * 2500 kg/m^3.
    {
        auto pSed = planet::evolvePlanet(42, 0.0, grid::PlanetaryGridSpec::fromLevels(1, 1, 3));
        const size_t n = size_t(pSed.grid->cells);
        const double area = pSed.grid->area[0];
        pSed.state.magmaOceanClosed = true;
        pSed.state.surfaceThermalResponse = 0.0;
        pSed.state.mantlePotentialKelvin = 1500.0;
        pSed.climate.surfaceKelvin = 288.0;
        pSed.state.surfacePressurePa = 101325.0;
        pSed.ocean.surfaceWater = 0.0;
        pSed.topography.elevation.assign(n, 0.0f);
        pSed.mantleTemp.assign(n, 0.0f);
        pSed.crust.magmaShare.assign(n, 0.0f);
        pSed.crust.felsic.assign(n, 0.0);
        pSed.crust.basalt.assign(n, 7'100.0 * area);
        pSed.crust.sediment.assign(n, 0.0);
        pSed.crust.basaltSediment.assign(n, 0.0);
        pSed.crust.cratonKeel.assign(n, 0.0f);
        pSed.crust.alteredCrust.assign(n, {});
        pSed.crust.magmaticCrust.assign(n, {});
        pSed.lid.solidLid.assign(n, 110'000.0f);
        // Deposit 2000 m solid felsic sediment + full pore water -> compacted thickness > 2000 m & higher overburden.
        pSed.crust.sediment[0] = 2000.0 * area;
        const auto dryComp = petrology::compactSedimentColumn(2000.0, 0.0, 0.0);
        pSed.crust.alteredCrust[0].sedimentPoreWater = dryComp.poreHeightM * area;
        const auto sharedSed = tectonics::compactedSedimentAt(pSed.crust, 0, area);
        const auto colLoad = tectonics::columnLoadAt(planet::planetColumnLoadView(pSed), 0);
        const double expectedMassKgM2 = sharedSed.solidMassKgM2 + sharedSed.poreWaterMassKgM2;
        const double expectedBasaltBaseM = sharedSed.compactedThicknessM + 7'100.0;
        require(sharedSed.compactedThicknessM > 2300.0 && sharedSed.poreWaterMassKgM2 > 3.0e5,
                "saturated sediment has positive Athy pore volume and pore-water overburden");
        requireNear(colLoad.basaltBaseM, expectedBasaltBaseM, 1.0e-9, "ColumnLoad basaltBaseM uses compacted sediment");
        // Drive subduction across edge 0 -> staged parcel basaltTopPressurePa must equal surfP + g * expectedMassKgM2.
        const int edge0 = pSed.grid->cellEdges[0][0];
        const int nb0 = pSed.grid->neighbors[0][0];
        const auto& e0 = pSed.grid->edges[size_t(edge0)];
        pSed.crust.felsic[size_t(nb0)] = 35'000.0 * pSed.grid->area[size_t(nb0)];
        pSed.lid.solidLid[size_t(nb0)] = 60'000.0f;
        pSed.lid.velocity[0] = e0.normal * (e0.left == 0 ? 0.02 : -0.02);
        std::vector<double> edgeComp(pSed.grid->edges.size(), 0.0);
        edgeComp[size_t(edge0)] = 1.0e14;
        tectonics::subductCrust(planet::planetSubductionContext(pSed), 1.0e6, nullptr, edgeComp);
        require(!pSed.tectonics.underthrust.empty() && !pSed.tectonics.underthrust.front().path.pending.empty(),
                "convergent oceanic-continental edge stages a slab parcel");
        const double stagedTopP = pSed.tectonics.underthrust.front().path.pending.front().intake.basaltTopPressurePa;
        const double expectedTopP = pSed.state.surfacePressurePa + physics::Gravity * expectedMassKgM2;
        const double uncompactedTopP = pSed.state.surfacePressurePa + physics::Gravity * 2000.0 * petrology::SedimentDensity;
        requireNear(stagedTopP, expectedTopP, 1.0e-5,
                    "SubductionIntake staged parcel topPressurePa matches ColumnLoad compacted saturated overburden");
        require(std::abs(stagedTopP - uncompactedTopP) > 5.0e6,
                "compacted saturated sediment overburden differs measurably (> 5 MPa) from raw solid * 2500");
    }

    // 3. Parabolic radiogenic geotherm channel flow (Jones & Maclennan 2005 / Jaupart & Mareschal 2015):
    //    60 km orogen with radiogenic bulge must be significantly more mobile than linear chord.
    const double topK = tectonics::conductiveGeothermAt(0.0, 120'000.0, 60'000.0, 288.0, 1500.0, 1.05e-6);
    const double midK = tectonics::conductiveGeothermAt(30'000.0, 120'000.0, 60'000.0, 288.0, 1500.0, 1.05e-6);
    const double botK = tectonics::conductiveGeothermAt(60'000.0, 120'000.0, 60'000.0, 288.0, 1500.0, 1.05e-6);
    const auto linProf = petrology::felsicChannelProfile(topK, botK);
    const auto parProf = petrology::felsicChannelProfile(topK, botK, midK);
    require(parProf.mobilityKelvin > linProf.mobilityKelvin + 40.0,
            "Parabolic radiogenic geotherm captures warm lower-crust channel mobility in 60 km orogens");

    // 4. Archean craton dry-olivine Te (Burov & Diament 1995): 200 km depleted craton Te ~ 70-95 km (> 40 km ocean!).
    auto pCrat = planet::evolvePlanet(42, 0.0, grid::PlanetaryGridSpec::fromLevels(1, 1, 3));
    const size_t nc = size_t(pCrat.grid->cells);
    pCrat.time = 4.5e9;
    pCrat.lid.solidLid.assign(nc, 200'000.0f);
    pCrat.crust.magmaShare.assign(nc, 0.0f);
    pCrat.crust.felsic.assign(nc, 41'500.0 * pCrat.grid->area[0]);
    pCrat.crust.cratonKeel.assign(nc, 1.0f);
    pCrat.climate.surfaceKelvin = 288.0;
    pCrat.state.surfaceThermalResponse = 0.0;
    pCrat.state.mantlePotentialKelvin = 1500.0;
    std::fill(pCrat.mantle.temp.begin(), pCrat.mantle.temp.end(), 0.0f);
    const double cratonTe = tectonics::effectiveElasticThicknessM(planet::planetElasticThicknessInput(pCrat), 0, false);
    require(cratonTe > 65'000.0 && cratonTe < 105'000.0,
            "Burov & Diament (1995) 200 km Archean craton achieves 65-105 km coupled dry-olivine Te");

    // 5. Wave 5 Block B locks:
    //    (a) Stalled dense slab thermally equilibrates and breaks off conservatively into mantle
    //        (Davies & von Blanckenburg 1995; van Hunen & Allen 2011) with zero zombie underthrust paths
    //        and < 1e-12 rock/water/carbon conservation; tiny decaying deep slabPullMass flushes to 0.
    {
        auto pBrk = planet::evolvePlanet(42, 0.0, grid::PlanetaryGridSpec::fromLevels(1, 1, 3));
        const size_t n = size_t(pBrk.grid->cells);
        pBrk.state.magmaOceanClosed = true;
        pBrk.state.mantlePotentialKelvin = 1550.0;
        pBrk.climate.surfaceKelvin = 288.0;
        pBrk.state.surfaceThermalResponse = 0.0;
        pBrk.lid.solidLid.assign(n, 85'000.0f);
        pBrk.crust.magmaShare.assign(n, 0.0f);
        pBrk.crust.basalt.assign(n, 7100.0 * pBrk.grid->area[0]);
        pBrk.crust.felsic.assign(n, 0.0);
        pBrk.crust.sediment.assign(n, 0.0);
        pBrk.crust.basaltSediment.assign(n, 0.0);
        pBrk.crust.alteredCrust.assign(n, {});
        pBrk.tectonics.slabBasalt.assign(n, {});
        pBrk.tectonics.slabPullMass.assign(n, {});
        pBrk.tectonics.slabWater.assign(n, {});
        pBrk.tectonics.slabBasalt[0][0] = 500.0; // sub-flush ghost residual
        pBrk.tectonics.slabPullMass[0][0] = 1.0e5; // sub-flush ghost pull
        const int32_t e0 = pBrk.grid->cellEdges[0][0];
        tectonics::SlabPathIntake stIntake{};
        stIntake.material = {1.0e12, 0.0, 2.0e11, 0.0, 5.0e10, 0.0, 0.0, 0.0, 1.0e16};
        stIntake.basaltTopPressurePa = 1.0e9;
        stIntake.basaltBasePressurePa = 1.2e9;
        stIntake.basaltKelvin = 900.0;
        stIntake.basaltTemperatureSpanK = 150.0;
        stIntake.shallowBasaltShare = 0.2;
        stIntake.thermalExcessKg = 5.0e17;
        stIntake.thermalThicknessM = 50'000.0;
        tectonics::SlabPathContact contact{0, e0, {}};
        contact.path.dipRad = petrology::SlabDefaultDipRad;
        contact.path.pending.push_back({0.0, 60'000.0, stIntake});
        contact.path.signedAttachedKg = 5.0e17;
        pBrk.tectonics.underthrust.push_back(contact);
        pBrk.carbon.mantleMol = 1.0e21;
        pBrk.carbon.carbonateMol = 1.0e20;
        pBrk.carbon.silicateCalciumMol = 1.0e22;
        pBrk.carbon.inventoryMol = carbon::atmosphericCarbonMol(planet::planetCarbonView(pBrk))
            + pBrk.carbon.dissolvedMol + pBrk.carbon.carbonateMol + pBrk.carbon.mantleMol + 1.0e16;
        pBrk.ledger.interiorBasalt = 0.0;
        pBrk.ledger.interiorFelsic = 0.0;
        pBrk.ledger.trappedWater = 0.0;
        pBrk.ledger.slabWater = 5.0e10;
        std::vector<double> zeroComp(pBrk.grid->edges.size(), 0.0);
        for (int step = 0; step < 12; ++step) {
            auto arc = tectonics::subductCrust(planet::planetSubductionContext(pBrk), 5.0e6, nullptr, zeroComp);
            if (step == 0) {
                require(pBrk.tectonics.slabPullMass[0][0] == 0.0 && pBrk.tectonics.slabBasalt[0][0] == 0.0,
                        "sub-threshold exponential decay ghost flushes cleanly to zero");
                require(arc[0].basalt == 0.0, "sub-threshold basalt flush emits zero spurious volcanic-arc supply");
            }
        }
        require(pBrk.tectonics.underthrust.empty(),
                "stalled dense slab thermally equilibrates and breaks off into mantle (zero zombie path)");
        requireNear(pBrk.ledger.interiorBasalt, 1.0e12 + 500.0, 1.0e-12,
                    "slab breakoff + ghost flush conserves basalt mass to < 1e-12");
        requireNear(pBrk.ledger.interiorFelsic, 2.0e11, 1.0e-12,
                    "slab breakoff conserves felsic sediment to < 1e-12");
        requireNear(pBrk.ledger.trappedWater, 5.0e10, 1.0e-12,
                    "slab breakoff conserves slab water to < 1e-12");
        require(carbon::carbonBudgetError(planet::planetCarbonView(pBrk)) < 1.0e-12,
                "slab breakoff conserves slab carbonate to < 1e-12");

        // Sub-flush legacy slabWater release (< 100 m^3) with populated marineCellM3 must still
        // place 100% of returnedWater into marineCellM3/freshwaterCellM3 (exact surfaceWater parity).
        auto pSubW = planet::evolvePlanet(42, 0.0, grid::PlanetaryGridSpec::fromLevels(1, 1, 3));
        const size_t nw = size_t(pSubW.grid->cells);
        pSubW.state.magmaOceanClosed = true;
        pSubW.lid.solidLid.assign(nw, 85'000.0f);
        pSubW.ocean.surfaceWater = 1.0e12;
        pSubW.ocean.marineCellM3.assign(nw, 1.0e12 / double(nw));
        pSubW.hydrology.freshwaterCellM3.assign(nw, 0.0);
        pSubW.hydrology.freshwaterVolume = 0.0;
        pSubW.tectonics.slabBasalt.assign(nw, {});
        pSubW.tectonics.slabPullMass.assign(nw, {});
        pSubW.tectonics.slabWater.assign(nw, {});
        pSubW.tectonics.slabWater[0][0] = {50.0, 0.0}; // sub-100 m^3 release
        pSubW.ledger.slabWater = 50.0;
        pSubW.ledger.trappedWater = 0.0;
        tectonics::subductCrust(planet::planetSubductionContext(pSubW), 5.0e6, nullptr);
        double storedW = pSubW.hydrology.freshwaterVolume;
        for (double w : pSubW.ocean.marineCellM3) storedW += w;
        requireNear(storedW, pSubW.ocean.surfaceWater, 1.0e-12,
                    "sub-flush slabWater release preserves exact sum(marineCellM3) + freshwater == surfaceWater");
    }

    //    (b) Jull & Kelemen (2001) §3.3 eclogite/garnet-granulite root foundering:
    //        overthickened 95 km hydrated arc basalt (even under thick transient convergence lid)
    //        founders >20% over 20 Myr, whereas cold dry cratonized lithosphere resists foundering.
    {
        auto pFnd = planet::evolvePlanet(42, 0.0, grid::PlanetaryGridSpec::fromLevels(1, 1, 3));
        const size_t n = size_t(pFnd.grid->cells);
        const double a = pFnd.grid->area[0];
        pFnd.state.magmaOceanClosed = true;
        pFnd.state.mantlePotentialKelvin = 1560.0;
        pFnd.climate.surfaceKelvin = 288.0;
        pFnd.state.surfaceThermalResponse = 0.0;
        pFnd.mantleTemp.assign(n, 0.0f);
        pFnd.lid.solidLid.assign(n, 240'000.0f); // transiently thickened convergence lid
        pFnd.crust.magmaShare.assign(n, 0.0f);
        pFnd.crust.felsic.assign(n, 0.0);
        pFnd.crust.basalt.assign(n, 95'000.0 * a);
        pFnd.crust.cratonKeel.assign(n, 0.0f);
        pFnd.crust.alteredCrust.assign(n, {});
        pFnd.crust.alteredCrust[0].shallowWater = 600.0 * a; // catalytic water > 0.15 wt%
        auto pColdCrat = pFnd;
        pColdCrat.crust.cratonKeel.assign(n, 0.9f);
        const double basBefore = pFnd.crust.basalt[0];
        tectonics::exchangeCrust(planet::planetCrustExchangeInput(pFnd), 20.0e6, nullptr);
        tectonics::exchangeCrust(planet::planetCrustExchangeInput(pColdCrat), 20.0e6, nullptr);
        require(pFnd.crust.basalt[0] < 0.80 * basBefore,
                "Jull & Kelemen (2001) 95 km hydrated non-cratonic mafic root founders >20% in 20 Myr");
        require(pColdCrat.crust.basalt[0] > 0.99 * basBefore,
                "cold dry cratonic lithosphere (cratonKeel=0.9) resists lower-crustal foundering");
    }

    // 6. Wave 5 Block C locks:
    //    (a) Stein & Stein (1992) GDH1 mature oceanic lithosphere (~85-105 km) + Jordan (1978)
    //        self-sustaining cratonic shield (keel > 0.6, lid > 170 km) surviving Tp = 1650 K without plume.
    {
        // Oceanic plate (7.1 km basalt, Tp = 1560 K): drips from 200 km toward ~95-105 km (Stein & Stein 1992).
        const double etaOcn = rheology::lidRootViscosity(0.0) * mantle::mantleSolidViscosityRatio(1560.0);
        const double ocnEq = tectonics::unstableLidAfter(200'000.0, 7'100.0, 1212.0, etaOcn, 5.0e8 * 31'557'600.0, 0.0);
        require(ocnEq > 85'000.0 && ocnEq < 110'000.0,
                "Stein & Stein (1992) GDH1 mature oceanic lithosphere equilibrates near ~95-100 km");

        // Continental shield (41.5 km felsic, initial keel=0.0, lid=140 km, Tp=1560 K, mTemp=0):
        // must bootstrap and sustain cratonKeel > 0.6 over 800 Myr (Lee et al. 2011 craton stabilization)
        // while Archean Tp=1650 K with mTemp=0 does NOT erode it, and a +200 K mantle plume DOES.
        auto pSh = planet::evolvePlanet(42, 0.0, grid::PlanetaryGridSpec::fromLevels(1, 1, 3));
        const size_t n = size_t(pSh.grid->cells);
        pSh.state.magmaOceanClosed = true;
        pSh.state.mantlePotentialKelvin = 1560.0;
        pSh.climate.surfaceKelvin = 288.0;
        pSh.state.surfaceThermalResponse = 0.0;
        pSh.mantleTemp.assign(n, 0.0f);
        pSh.lid.solidLid.assign(n, 140'000.0f);
        pSh.crust.magmaShare.assign(n, 0.0f);
        pSh.crust.felsic.assign(n, 0.0);
        for (size_t i = 0; i < n; ++i) pSh.crust.felsic[i] = 41'500.0 * pSh.grid->area[i];
        pSh.crust.basalt.assign(n, 0.0);
        pSh.crust.cratonKeel.assign(n, 0.0f);
        pSh.crust.alteredCrust.assign(n, {});
        for (int s = 0; s < 80; ++s) {
            tectonics::stepLid(planet::planetLidStepView(pSh), 0, 288.0, 0.0145 * 10.0e6 * 31'557'600.0,
                               10.0e6 * 31'557'600.0, 1560.0, 0.0);
            tectonics::exchangeCrust(planet::planetCrustExchangeInput(pSh), 10.0e6, nullptr);
        }
        require(pSh.crust.cratonKeel[0] > 0.55f && pSh.lid.solidLid[0] > 180'000.0f,
                "Jordan (1978) continental shield bootstraps cratonKeel > 0.55 and thick >180 km keel");

        // Hot plume (mTemp = +200 K) MUST erode cratonic keel, whereas global Tp = 1650 K with mTemp = 0 preserves it.
        auto pWarmBg = pSh;
        pWarmBg.state.mantlePotentialKelvin = 1650.0;
        auto pPlume = pSh;
        pPlume.mantleTemp.assign(n, 200.0f);
        for (int s = 0; s < 10; ++s) {
            tectonics::stepLid(planet::planetLidStepView(pPlume), 0, 288.0, 0.015 * 10.0e6 * 31'557'600.0,
                               10.0e6 * 31'557'600.0, 1800.0, 200.0);
            tectonics::exchangeCrust(planet::planetCrustExchangeInput(pPlume), 10.0e6, nullptr);
            tectonics::exchangeCrust(planet::planetCrustExchangeInput(pWarmBg), 10.0e6, nullptr);
        }
        require(pWarmBg.crust.cratonKeel[0] > 0.50f && pPlume.crust.cratonKeel[0] < pWarmBg.crust.cratonKeel[0] - 0.10f,
                "Archean Tp=1650 K preserves mature craton keel while +200 K mantle plume erodes it (Davies 1994; Sleep 1994)");
    }

    //    (b) Bird (1991) / Clark & Royden (2000) / Beaumont et al. (2004) / Wen et al. (2021)
    //        lower-crustal channel flow on L5 (~223 km Tibetan margin scale): hot 60 km plateau
    //        next to 32 km margin collapses >8 km in 50 Myr, while cold 38 km craton stays frozen.
    {
        auto pPlat = planet::evolveStandardPlanet(42, 0.0);
        const size_t n = size_t(pPlat.grid->cells);
        pPlat.time = 4.0e9;
        pPlat.state.magmaOceanClosed = true;
        pPlat.state.mantlePotentialKelvin = 1560.0;
        pPlat.climate.surfaceKelvin = 288.0;
        pPlat.state.surfaceThermalResponse = 0.0;
        pPlat.mantleTemp.assign(n, 0.0f);
        pPlat.lid.solidLid.assign(n, 110'000.0f);
        pPlat.crust.magmaShare.assign(n, 0.0f);
        pPlat.crust.basalt.assign(n, 0.0);
        pPlat.crust.sediment.assign(n, 0.0);
        pPlat.crust.basaltSediment.assign(n, 0.0);
        pPlat.crust.cratonKeel.assign(n, 0.0f);
        pPlat.crust.alteredCrust.assign(n, {});
        for (size_t i = 0; i < n; ++i) pPlat.crust.felsic[i] = 32'000.0 * pPlat.grid->area[i];
        pPlat.crust.felsic[0] = 60'000.0 * pPlat.grid->area[0];

        auto pCratPlat = pPlat;
        pCratPlat.lid.solidLid.assign(n, 200'000.0f);
        pCratPlat.crust.cratonKeel.assign(n, 0.9f);
        pCratPlat.crust.felsic[0] = 38'000.0 * pCratPlat.grid->area[0];

        for (int s = 0; s < 10; ++s) {
            tectonics::exchangeCrust(planet::planetCrustExchangeInput(pPlat), 5.0e6, nullptr);
            tectonics::exchangeCrust(planet::planetCrustExchangeInput(pCratPlat), 5.0e6, nullptr);
        }
        const double hotEndM = pPlat.crust.felsic[0] / pPlat.grid->area[0];
        const double cratEndM = pCratPlat.crust.felsic[0] / pCratPlat.grid->area[0];
        require(hotEndM < 52'000.0 && hotEndM > 32'000.0,
                "Beaumont et al. (2004) / Wen et al. (2021) hot 60 km plateau collapses >8 km in 50 Myr");
        requireNear(cratEndM, 38'000.0, 1.0e-3,
                    "cold 38 km craton stays rigid under lower-crustal channel flow over 50 Myr");
    }
}

void checkWave6SlabGuideOuterRiseAndPullApart() {
    // 1. Elsasser (1969) / Bott (1993) / Conrad & Lithgow-Bertelloni (2002) tensile stress guide:
    //    exact Mohr-Coulomb hydrostatic extensional capacity at 35 km (~2.58 TN/m < 5.3 TN/m),
    //    whereas mature 95 km oceanic plate exceeds the 5.3 TN/m Schellart (2004) net slab-pull ceiling.
    const double guide35 = tectonics::plateTensileGuideNPerM(35'000.0);
    const double guide95 = tectonics::plateTensileGuideNPerM(95'000.0);
    require(guide35 > 2.4e12 && guide35 < 2.8e12 && guide35 < tectonics::MaxNetSlabPullNPerM,
            "Elsasser (1969) / Bott (1993) 35 km oceanic plate tensile guide is ~2.58 TN/m (< 2.8 TN/m)");
    require(guide95 > tectonics::MaxNetSlabPullNPerM,
            "mature 95 km oceanic plate transmits the full 5.3 TN/m Schellart (2004) ceiling");

    // 2. computeSlabForcing: (a) buoyant negative attached mass injects ZERO backward kick & drag
    //    (Gurnis et al. 2004), (b) single-edge 95 km donor distributes 50/50 onto trailing outer-rise
    //    conserving exact total force magnitude & area-weighted drag (Watts 2001; Elsasser 1969),
    //    (c) thin 35 km donor caps at plateTensileGuideNPerM(35 km), and (d) multi-edge concave donor
    //    caps at effective trench diameter 2*sqrt(A/pi).
    auto runSlabCase = [](double lidM, std::initializer_list<std::pair<int, double>> edgeMasses) {
        auto p = planet::evolvePlanet(42, 0.0, grid::PlanetaryGridSpec::fromLevels(2, 2, 4));
        const auto& grid = *p.grid;
        const size_t n = size_t(grid.cells);
        p.state.magmaOceanClosed = true;
        p.state.mantlePotentialKelvin = 1600.0;
        p.climate.surfaceKelvin = 288.0;
        p.state.surfaceThermalResponse = 0.0;
        p.state.lithosphereM = lidM;
        p.lid.solidLid.assign(n, float(lidM));
        p.lid.velocity.assign(n, geometry::Vec3{});
        p.mantleTemp.assign(n, 0.0f);
        p.tectonics.underthrust.clear();
        p.tectonics.slabPullMass.assign(n, std::array<double, 6>{});
        for (const auto& [k, kg] : edgeMasses) {
            tectonics::SlabPathContact c{};
            c.donor = 0;
            c.edge = grid.cellEdges[0][size_t(k)];
            c.path.signedAttachedKg = kg;
            p.tectonics.underthrust.push_back(c);
        }
        std::vector<double> cachedLid(n, lidM), localMantleK(n, 1600.0);
        std::vector<geometry::Vec3> basalTarget(n, geometry::Vec3{});
        std::vector<tectonics::ColumnLoad> loads(n);
        for (size_t i = 0; i < n; ++i) loads[i].sinking.excessKgM2 = 1.5e6;
        std::vector<geometry::Vec3> slabPull(n);
        std::vector<double> drag(n, 0.0), triComp(grid.triangles.size(), 1.0), stressGuide(n, 0.0);
        const tectonics::SlabForcingContext sctx{grid, p.crust, p.lid, p.tectonics, p.mantleTemp,
                                                 p.time, p.climate.surfaceKelvin, p.state.surfaceThermalResponse,
                                                 p.state.mantlePotentialKelvin, p.state.lithosphereM};
        const tectonics::SlabForcingView sview{cachedLid, basalTarget, localMantleK, loads, {}};
        tectonics::SlabForcingResult sout{slabPull, drag, triComp, stressGuide};
        tectonics::computeSlabForcing(sctx, sview, sout, nullptr);
        return std::tuple{p, slabPull, drag};
    };

    // (a) Buoyant negative attached mass -> exact zero force and drag everywhere.
    {
        auto [p, pull, drag] = runSlabCase(60'000.0, {{0, -1.0e20}});
        double maxPull = 0.0, maxDrag = 0.0;
        for (size_t i = 0; i < pull.size(); ++i) {
            maxPull = std::max(maxPull, length(pull[i]));
            maxDrag = std::max(maxDrag, drag[i]);
        }
        require(maxPull == 0.0 && maxDrag == 0.0,
                "Gurnis et al. (2004) buoyant negative slab contact never injects zero-drag backward kicks");
    }

    // (b) 95 km single-edge donor: exact 50/50 split onto trailing outer-rise conserving total force & drag.
    {
        auto [p, pull, drag] = runSlabCase(95'000.0, {{0, 1.0e20}});
        const auto& grid = *p.grid;
        const int over = grid.neighbors[0][0];
        const double edgeLen = grid.edges[size_t(grid.cellEdges[0][0])].length;
        const double expectedDonorTotalN = std::min(
            tectonics::MaxNetSlabPullNPerM * edgeLen,
            tectonics::MaxNetSlabPullNPerM * (2.0 * std::sqrt(grid.area[0] / std::numbers::pi)));
        double donorAndOuterForceMag = length(pull[0]);
        double donorAndOuterAreaDrag = grid.area[0] * drag[0];
        int outerCount = 0;
        for (uint8_t k = 0; k < grid.degree[0]; ++k) {
            const int nb = grid.neighbors[0][k];
            if (nb == over) continue;
            const double f = length(pull[size_t(nb)]);
            if (f > 0.0) {
                ++outerCount;
                donorAndOuterForceMag += f;
                donorAndOuterAreaDrag += grid.area[size_t(nb)] * drag[size_t(nb)];
            }
        }
        require(outerCount >= 1, "Watts (2001) / Elsasser (1969) outer-rise gather populates trailing seaward ring");
        requireNear(length(pull[0]), 0.5 * expectedDonorTotalN, 1.0e-12,
                    "donor retains exactly 50% of horizontal slab pull when trailing outer-rise exists");
        requireNear(donorAndOuterForceMag, expectedDonorTotalN, 1.0e-12,
                    "outer-rise gather conserves exact total horizontal slab-pull magnitude");
        requireNear(donorAndOuterAreaDrag, 2.0 * grid.area[0] * drag[0], 1.0e-12,
                    "outer-rise gather conserves exact area-weighted passive drag");
    }

    // (b2) Stress-guide-bounded megathrust decoupling & outer-rise donorStressGuide continuity:
    //      mature 95 km donor decouples the megathrust and propagates donorStressGuide onto its
    //      trailing outer-rise ring, while a thin 4 km lid with low tensile capacity stays coupled.
    //      Also verifies empty triCompliance/donorStressGuide outputs do not crash, and overriding
    //      trench suction respects both plateTensileGuideNPerM and terminalSlabSpeed drag cap.
    {
        auto evalGuideAndComp = [](double lidM) {
            auto p = planet::evolvePlanet(42, 0.0, grid::PlanetaryGridSpec::fromLevels(2, 2, 4));
            const auto& grid = *p.grid;
            const size_t n = size_t(grid.cells);
            p.state.magmaOceanClosed = true;
            p.state.mantlePotentialKelvin = 1600.0;
            p.climate.surfaceKelvin = 288.0;
            p.state.surfaceThermalResponse = 0.0;
            p.state.lithosphereM = lidM;
            p.lid.solidLid.assign(n, float(lidM));
            p.lid.velocity.assign(n, geometry::Vec3{});
            p.mantleTemp.assign(n, 0.0f);
            const int eIdx = grid.cellEdges[0][0];
            const auto& edge = grid.edges[size_t(eIdx)];
            p.tectonics.underthrust.clear();
            tectonics::SlabPathContact c{};
            c.donor = 0;
            c.edge = eIdx;
            c.path.signedAttachedKg = 1.0e20;
            p.tectonics.underthrust.push_back(c);
            std::vector<double> cachedLid(n, lidM), localMantleK(n, 1600.0);
            std::vector<geometry::Vec3> basalTarget(n, geometry::Vec3{});
            std::vector<tectonics::ColumnLoad> loads(n);
            for (size_t i = 0; i < n; ++i) loads[i].sinking.excessKgM2 = 1.5e6;
            std::vector<geometry::Vec3> slabPull(n);
            std::vector<double> drag(n, 0.0), triComp(grid.triangles.size(), 1.0), stressGuide(n, 0.0);
            const tectonics::SlabForcingContext sctx{grid, p.crust, p.lid, p.tectonics, p.mantleTemp,
                                                     p.time, p.climate.surfaceKelvin, p.state.surfaceThermalResponse,
                                                     p.state.mantlePotentialKelvin, p.state.lithosphereM};
            const tectonics::SlabForcingView sview{cachedLid, basalTarget, localMantleK, loads, {}};
            tectonics::SlabForcingResult sout{slabPull, drag, triComp, stressGuide};
            tectonics::computeSlabForcing(sctx, sview, sout, nullptr);
            double maxOuterGuide = 0.0;
            const int over = grid.neighbors[0][0];
            for (uint8_t k = 0; k < grid.degree[0]; ++k) {
                const int nb = grid.neighbors[0][k];
                if (nb != over) maxOuterGuide = std::max(maxOuterGuide, stressGuide[size_t(nb)]);
            }
            return std::pair{triComp[size_t(edge.triA)], maxOuterGuide};
        };
        const auto [comp95, outerGuide95] = evalGuideAndComp(95'000.0);
        const auto [comp4, outerGuide4] = evalGuideAndComp(4'000.0);
        require(comp95 < 0.05 && outerGuide95 > 0.10,
                "mature 95 km trench decouples megathrust and propagates donorStressGuide to outer-rise ring");
        require(comp4 > comp95,
                "stress-guide-bounded megathrust decoupling stays tighter on thin 4 km lid than 95 km lid");

        // Overriding trench suction cap (MaxTrenchSuctionShare * plateTensileGuide * 2*sqrt(A/pi)) &
        // rollback vCap <= terminalSlabSpeed (Goes et al. 2008; Schellart et al. 2007), plus empty optional spans.
        auto pSuc = planet::evolvePlanet(42, 0.0, grid::PlanetaryGridSpec::fromLevels(2, 2, 4));
        const auto& grid = *pSuc.grid;
        const size_t n = size_t(grid.cells);
        const int over = 0;
        pSuc.state.magmaOceanClosed = true;
        pSuc.state.mantlePotentialKelvin = 1600.0;
        pSuc.climate.surfaceKelvin = 288.0;
        pSuc.state.surfaceThermalResponse = 0.0;
        pSuc.state.lithosphereM = 95'000.0;
        pSuc.lid.solidLid.assign(n, 95'000.0f);
        pSuc.lid.solidLid[size_t(over)] = 35'000.0f; // thin overriding sliver
        pSuc.lid.velocity.assign(n, geometry::Vec3{});
        pSuc.mantleTemp.assign(n, 300.0f); // hot local mantle anomaly -> high raw rollbackSpeed
        pSuc.tectonics.underthrust.clear();
        for (uint8_t k = 0; k < 3; ++k) {
            tectonics::SlabPathContact c{};
            c.donor = grid.neighbors[size_t(over)][k];
            c.edge = grid.cellEdges[size_t(over)][k];
            c.path.signedAttachedKg = 1.0e20;
            pSuc.tectonics.underthrust.push_back(c);
        }
        std::vector<double> cachedLid(n, 95'000.0), localMantleK(n, 1900.0);
        cachedLid[size_t(over)] = 35'000.0;
        std::vector<geometry::Vec3> basalTarget(n, geometry::Vec3{});
        std::vector<tectonics::ColumnLoad> loads(n);
        for (size_t i = 0; i < n; ++i) loads[i].sinking.excessKgM2 = 1.5e6;
        std::vector<geometry::Vec3> slabPull(n);
        std::vector<double> drag(n, 0.0), emptyTri, emptyGuide;
        const tectonics::SlabForcingContext sctx{grid, pSuc.crust, pSuc.lid, pSuc.tectonics, pSuc.mantleTemp,
                                                 pSuc.time, pSuc.climate.surfaceKelvin, pSuc.state.surfaceThermalResponse,
                                                 pSuc.state.mantlePotentialKelvin, pSuc.state.lithosphereM};
        const tectonics::SlabForcingView sview{cachedLid, basalTarget, localMantleK, loads, {}};
        tectonics::SlabForcingResult sout{slabPull, drag, emptyTri, emptyGuide};
        tectonics::computeSlabForcing(sctx, sview, sout, nullptr);
        const double overCapN = tectonics::MaxTrenchSuctionShare * tectonics::plateTensileGuideNPerM(35'000.0)
            * (2.0 * std::sqrt(grid.area[size_t(over)] / std::numbers::pi));
        const double sucMag = length(slabPull[size_t(over)]);
        const double minDragAtTerminal = (sucMag * astronomy::JulianYear)
            / (0.15 * grid.area[size_t(over)] * petrology::BasalDrag);
        require(sucMag > 0.0 && sucMag <= overCapN * (1.0 + 1.0e-12),
                "overriding trench suction caps at MaxTrenchSuctionShare * plateTensileGuide * 2*sqrt(A/pi)");
        require(drag[size_t(over)] >= minDragAtTerminal * (1.0 - 1.0e-6),
                "Goes et al. (2008): trench-suction drag bounds rollback vCap by Stokes terminalSlabSpeed");
    }

    // (b3) Lallemand et al. (2005) / Heuret & Lallemand (2005) obliquity gate & single-bestEdge nucleation:
    //      predominantly strike-slip edge (closing=0.5 cm/yr, vTan=5 cm/yr) does not nucleate a new slab,
    //      pure convergence (closing=5 cm/yr, vTan=0) does, and competing convergent edges on a fresh
    //      donor open at most 1 new trench edge.
    {
        auto runNucleation = [](double vNormalMPerYr, double vTanMPerYr, bool twoCompetingEdges = false) {
            auto p = planet::evolvePlanet(42, 0.0, grid::PlanetaryGridSpec::fromLevels(2, 2, 4));
            const auto& g = *p.grid;
            const size_t n = size_t(g.cells);
            p.state.magmaOceanClosed = true;
            p.state.mantlePotentialKelvin = 1580.0;
            p.climate.surfaceKelvin = 288.0;
            p.state.surfaceThermalResponse = 0.0;
            p.state.lithosphereM = 80'000.0;
            p.lid.solidLid.assign(n, 80'000.0f);
            p.lid.velocity.assign(n, geometry::Vec3{});
            p.crust.magmaShare.assign(n, 0.0f);
            p.crust.felsic.assign(n, 0.0);
            p.crust.basalt.assign(n, 0.0);
            for (size_t i = 0; i < n; ++i) p.crust.basalt[i] = 7'000.0 * g.area[i];
            const int e0 = g.cellEdges[0][0];
            const auto& edge0 = g.edges[size_t(e0)];
            const int over0 = edge0.left == 0 ? edge0.right : edge0.left;
            p.crust.felsic[size_t(over0)] = 35'000.0 * g.area[size_t(over0)];
            const geometry::Vec3 towardOver0 = edge0.normal * (edge0.left == 0 ? 1.0 : -1.0);
            const geometry::Vec3 tangent = normalized(cross(g.centre[0], towardOver0));
            p.lid.velocity[0] = towardOver0 * vNormalMPerYr + tangent * vTanMPerYr;
            p.tectonics.damage.assign(n, 0.8f);
            p.tectonics.underthrust.clear();
            std::vector<double> comp(g.edges.size(), 0.0), locClose(g.edges.size(), 0.0);
            comp[size_t(e0)] = 5.0e12;
            locClose[size_t(e0)] = vNormalMPerYr;
            if (twoCompetingEdges) {
                const int e1 = g.cellEdges[0][1];
                const auto& edge1 = g.edges[size_t(e1)];
                const int over1 = edge1.left == 0 ? edge1.right : edge1.left;
                p.crust.felsic[size_t(over1)] = 35'000.0 * g.area[size_t(over1)];
                const geometry::Vec3 towardOver1 = edge1.normal * (edge1.left == 0 ? 1.0 : -1.0);
                p.lid.velocity[0] = normalized(towardOver0 + towardOver1) * vNormalMPerYr;
                comp[size_t(e1)] = 5.0e12;
                locClose[size_t(e1)] = 0.8 * vNormalMPerYr;
            }
            tectonics::subductCrust(planet::planetSubductionContext(p), 1.0e6, nullptr, comp, {}, {}, locClose);
            return p.tectonics.underthrust.size();
        };
        require(runNucleation(0.005, 0.05) == 0 && runNucleation(0.05, 0.0) == 1
                && runNucleation(0.05, 0.0, true) == 1,
                "Lallemand et al. (2005) obliquity gate rejects >63 deg strike-slip edges and opens at most 1 bestEdge");
    }

    // (b4) Watts (2001) §3.6 / Turcotte & Schubert (2014) §3.16 pure SI flexural shadow chord radius:
    //      a mature 85 km oceanic plate (pi*alpha > 1.15*meanSpacing) shadows its trailing neighbor by
    //      exact chord radius, whereas a thin 25 km plate (pi*alpha < chord) does NOT artificially shadow
    //      an out-of-range 1-ring neighbor.
    {
        auto testShadowForLid = [](double lidM) -> bool {
            auto p = planet::evolveStandardPlanet(42, 0.0);
            const auto& g = *p.grid;
            const size_t n = size_t(g.cells);
            p.state.magmaOceanClosed = true;
            p.state.mantlePotentialKelvin = 1580.0;
            p.climate.surfaceKelvin = 288.0;
            p.state.surfaceThermalResponse = 0.0;
            p.state.lithosphereM = lidM;
            p.lid.solidLid.assign(n, float(lidM));
            p.lid.velocity.assign(n, geometry::Vec3{});
            p.crust.magmaShare.assign(n, 0.0f);
            p.crust.felsic.assign(n, 0.0);
            p.crust.basalt.assign(n, 0.0);
            for (size_t i = 0; i < n; ++i) p.crust.basalt[i] = 6'000.0 * g.area[i];
            int donor = -1, over = -1, e0 = -1, back = -1;
            for (int c = 12; c < g.cells && back < 0; ++c) {
                if (g.degree[size_t(c)] != 6) continue;
                const int candOver = g.neighbors[size_t(c)][0];
                const geometry::Vec3 dir0 = normalized(g.centre[size_t(candOver)] - g.centre[size_t(c)]);
                for (uint8_t k = 0; k < g.degree[size_t(c)]; ++k) {
                    const int nb = g.neighbors[size_t(c)][k];
                    const geometry::Vec3 step = g.centre[size_t(nb)] - g.centre[size_t(c)];
                    const double chordM = length(step) * 6'371'000.0;
                    if (dot(step, dir0) < 0.0 && chordM > 1.15 * g.meanSpacing) {
                        donor = c; over = candOver; e0 = g.cellEdges[size_t(c)][0]; back = nb; break;
                    }
                }
            }
            require(back >= 0, "found interior hexagonal L5 donor with trailing 1-ring chord > 1.15*meanSpacing");
            int backEdge = -1;
            for (uint8_t k = 0; k < g.degree[size_t(back)]; ++k) {
                const int nb = g.neighbors[size_t(back)][k];
                if (nb != donor && nb != over) { backEdge = g.cellEdges[size_t(back)][k]; break; }
            }
            require(backEdge >= 0, "found candidate duplicate ocean edge on trailing neighbor");
            p.lid.solidLid[size_t(back)] = float(std::max(lidM, 42'000.0));
            p.tectonics.damage.assign(n, 0.8f);
            p.tectonics.underthrust.clear();
            tectonics::SlabPathContact existing{};
            existing.donor = donor;
            existing.edge = e0;
            existing.path.signedAttachedKg = 1.0e20;
            tectonics::SlabPathParcel parcel{};
            parcel.farM = 250'000.0;
            parcel.intake.material.basalt = 1.0e12;
            existing.path.pending.push_back(parcel);
            p.tectonics.underthrust.push_back(existing);
            const auto& be = g.edges[size_t(backEdge)];
            const geometry::Vec3 towardBackOver = be.normal * (be.left == back ? 1.0 : -1.0);
            p.lid.velocity[size_t(back)] = towardBackOver * 0.05;
            std::vector<double> comp(g.edges.size(), 0.0), locClose(g.edges.size(), 0.0);
            comp[size_t(backEdge)] = 5.0e12;
            locClose[size_t(backEdge)] = 0.05;
            tectonics::subductCrust(planet::planetSubductionContext(p), 1.0e6, nullptr, comp, {}, {}, locClose);
            for (const auto& c : p.tectonics.underthrust)
                if (c.edge == backEdge) return true;
            return false;
        };
        require(!testShadowForLid(85'000.0) && testShadowForLid(25'000.0),
                "Watts (2001) §3.6 pure SI flexural shadow blocks in-range mature plate and never artificially shadows out-of-range thin plate");
    }

    // (b5) Jordan (1978) / Lee et al. (2011) quiescent craton maturation & Vanderhaeghe & Teyssier (2001)
    //      orogenic channel-flow thermal lid cap on L5 (~223 km Tibetan scale): actively shortening orogen
    //      does not grow cratonKeel, and advectively thickened 190 km non-cratonic plateau still collapses >6 km in 50 Myr.
    {
        auto pAct = planet::evolveStandardPlanet(42, 0.0);
        const size_t n = size_t(pAct.grid->cells);
        pAct.time = 4.0e9;
        pAct.state.magmaOceanClosed = true;
        pAct.state.mantlePotentialKelvin = 1560.0;
        pAct.climate.surfaceKelvin = 288.0;
        pAct.state.surfaceThermalResponse = 0.0;
        pAct.mantleTemp.assign(n, 0.0f);
        pAct.lid.solidLid.assign(n, 190'000.0f);
        pAct.lid.divergence.assign(n, -1.0e-7f); // actively shortening orogen
        pAct.crust.magmaShare.assign(n, 0.0f);
        pAct.crust.basalt.assign(n, 0.0);
        pAct.crust.sediment.assign(n, 0.0);
        pAct.crust.basaltSediment.assign(n, 0.0);
        pAct.crust.cratonKeel.assign(n, 0.0f);
        pAct.crust.alteredCrust.assign(n, {});
        for (size_t i = 0; i < n; ++i) pAct.crust.felsic[i] = 32'000.0 * pAct.grid->area[i];
        pAct.crust.felsic[0] = 60'000.0 * pAct.grid->area[0];
        auto pQuiet = pAct;
        pQuiet.lid.divergence.assign(n, 0.0f);
        for (int s = 0; s < 10; ++s) {
            tectonics::exchangeCrust(planet::planetCrustExchangeInput(pAct), 5.0e6, nullptr);
            tectonics::exchangeCrust(planet::planetCrustExchangeInput(pQuiet), 5.0e6, nullptr);
        }
        require(pAct.crust.cratonKeel[0] == 0.0f && pQuiet.crust.cratonKeel[0] > 0.05f,
                "Jordan (1978) / Lee et al. (2011): actively shortening orogen does not mature cratonKeel while quiescent shield does");
        const double actPlateauEndM = pAct.crust.felsic[0] / pAct.grid->area[0];
        require(actPlateauEndM < 54'000.0,
                "Vanderhaeghe & Teyssier (2001): non-cratonic 60 km plateau with 190 km advected lid still collapses >6 km in 50 Myr");
    }

    // (c) Thin 35 km donor vs 95 km donor AND multi-edge concave donor diameter cap.
    {
        auto [p35, pull35, drag35] = runSlabCase(35'000.0, {{0, 1.0e20}, {1, 1.0e20}, {2, 1.0e20}});
        const auto& grid = *p35.grid;
        double sum35 = 0.0;
        const int o0 = grid.neighbors[0][0], o1 = grid.neighbors[0][1], o2 = grid.neighbors[0][2];
        for (size_t i = 0; i < pull35.size(); ++i) {
            if (int(i) == o0 || int(i) == o1 || int(i) == o2) continue;
            sum35 += length(pull35[i]);
        }
        const double cellCap35 = guide35 * (2.0 * std::sqrt(grid.area[0] / std::numbers::pi));
        require(sum35 <= cellCap35 * (1.0 + 1.0e-12) && sum35 > 0.5 * cellCap35,
                "multi-edge 35 km concave donor caps total transmitted slab pull at plateTensileGuide * 2*sqrt(A/pi)");
    }

    // 3. Mann et al. (1983) / Wakabayashi et al. (2004) pull-apart localization:
    //    undamaged oceanic interior behind oblique trenches undergoes ZERO pull-apart thinning,
    //    while continental strike-slip belts and mature oceanic transforms still subside & conserve crust.
    {
        auto makeTranstensionPlanet = [](double felsicM, float damage) {
            auto p = planet::evolvePlanet(42, 0.0, grid::PlanetaryGridSpec::fromLevels(2, 2, 4));
            const size_t n = size_t(p.grid->cells);
            p.lid.solidLid.assign(n, 60'000.0f);
            p.lid.shearRate.assign(n, 0.0f);
            p.lid.divergence.assign(n, 0.0f);
            p.lid.shearRate[0] = 4.0e-7f;
            p.lid.divergence[0] = 1.5e-7f;
            p.tectonics.damage.assign(n, damage);
            p.crust.felsic.assign(n, 0.0);
            p.crust.basalt.assign(n, 0.0);
            for (size_t i = 0; i < n; ++i) {
                p.crust.felsic[i] = felsicM * p.grid->area[i];
                p.crust.basalt[i] = 7'000.0 * p.grid->area[i];
            }
            p.crust.alteredCrust.assign(n, {});
            return p;
        };
        auto pOcnIntact = makeTranstensionPlanet(0.0, 0.05f);
        const double ocnBas0 = pOcnIntact.crust.basalt[0];
        tectonics::stepBasinSubsidence(planet::planetCrustExchangeInput(pOcnIntact), 1.0e6, 1.0e6 * 31'557'600.0, 1.0, nullptr);
        require(pOcnIntact.lid.solidLid[0] == 60'000.0f && pOcnIntact.crust.basalt[0] == ocnBas0,
                "Mann et al. (1983) / Wakabayashi et al. (2004): undamaged oceanic interior does not suffer pull-apart thinning");

        auto pCont = makeTranstensionPlanet(35'000.0, 0.05f);
        double felSumBefore = 0.0;
        for (double v : pCont.crust.felsic) felSumBefore += v;
        tectonics::stepBasinSubsidence(planet::planetCrustExchangeInput(pCont), 1.0e6, 1.0e6 * 31'557'600.0, 1.0, nullptr);
        double felSumAfter = 0.0;
        for (double v : pCont.crust.felsic) felSumAfter += v;
        require(pCont.lid.solidLid[0] < 59'000.0f,
                "continental releasing bend (35 km felsic) still subsides via pull-apart thinning");
        requireNear(felSumAfter, felSumBefore, 1.0e-12, "continental pull-apart thinning conserves felsic mass");

        auto pMatureOcn = makeTranstensionPlanet(0.0, 0.40f);
        tectonics::stepBasinSubsidence(planet::planetCrustExchangeInput(pMatureOcn), 1.0e6, 1.0e6 * 31'557'600.0, 1.0, nullptr);
        require(pMatureOcn.lid.solidLid[0] < 59'000.0f,
                "mature fault-damaged oceanic transform (damage=0.40) retains pull-apart thinning");
    }

    // 4. Wave 7 locks:
    //    (a) Low-Peclet creeping slab breakoff (Davies & von Blanckenburg 1995; van Hunen & Allen 2011;
    //        Duretz et al. 2011): a creeping trench (0.05 mm/yr) whose deep >=90% extent is thermally
    //        equilibrated detaches conservatively into the mantle instead of surviving behind a tiny cold stub.
    {
        auto p = planet::evolvePlanet(42, 0.0, grid::PlanetaryGridSpec::fromLevels(2, 2, 4));
        const auto& g = *p.grid;
        const size_t n = size_t(g.cells);
        p.state.magmaOceanClosed = true;
        p.state.mantlePotentialKelvin = 1600.0;
        p.climate.surfaceKelvin = 288.0;
        p.state.surfaceThermalResponse = 0.0;
        p.state.lithosphereM = 70'000.0;
        p.lid.solidLid.assign(n, 70'000.0f);
        p.lid.velocity.assign(n, geometry::Vec3{});
        p.crust.magmaShare.assign(n, 0.0f);
        p.crust.felsic.assign(n, 0.0);
        p.crust.basalt.assign(n, 0.0);
        for (size_t i = 0; i < n; ++i) {
            const double addBas = 7'000.0 * g.area[i] - p.crust.basalt[i];
            p.crust.basalt[i] += addBas;
            p.ledger.initialBasalt += addBas;
        }
        p.crust.alteredCrust.assign(n, {});
        p.mantleTemp.assign(n, 0.0f);
        const int e0 = g.cellEdges[0][0];
        const auto& edge0 = g.edges[size_t(e0)];
        const int over0 = edge0.left == 0 ? edge0.right : edge0.left;
        const double addFel = 35'000.0 * g.area[size_t(over0)] - p.crust.felsic[size_t(over0)];
        p.crust.felsic[size_t(over0)] += addFel;
        p.ledger.initialFelsic += addFel;
        const geometry::Vec3 towardOver = edge0.normal * (edge0.left == 0 ? 1.0 : -1.0);
        p.lid.velocity[0] = towardOver * 5.0e-5; // creeping 0.05 mm/yr
        p.tectonics.damage.assign(n, 0.8f);
        p.tectonics.underthrust.clear();
        tectonics::SlabPathContact creeping{};
        creeping.donor = 0;
        creeping.edge = e0;
        creeping.path.dipRad = petrology::SlabDefaultDipRad;
        creeping.path.signedAttachedKg = 5.0e18;
        tectonics::SlabPathParcel hotDeep{};
        hotDeep.nearM = 4'000.0;
        hotDeep.farM = 200'000.0;
        hotDeep.intake.thermalThicknessM = 70'000.0;
        hotDeep.intake.thermalExcessKg = 5.0e18;
        hotDeep.intake.basaltTopPressurePa = 3.5e9;
        hotDeep.intake.basaltBasePressurePa = 3.7e9;
        hotDeep.intake.basaltKelvin = 1580.0;
        hotDeep.intake.basaltTemperatureSpanK = 5.0;
        hotDeep.intake.material.basalt = 2.0e13;
        hotDeep.intake.material.buriedWater = 1.0e11;
        // Pre-existing 4 km merged rear parcel (> vCrit * 1 Myr = 0.45 km, < arcPathM / 24)
        // proves breakoff uses instantaneous job.depth / dtYears, not merged rear-parcel span.
        tectonics::SlabPathParcel rearStub{};
        rearStub.nearM = 0.0;
        rearStub.farM = 4'000.0;
        rearStub.intake.thermalThicknessM = 70'000.0;
        rearStub.intake.basaltKelvin = 450.0;
        rearStub.intake.material.basalt = 4.0e11;
        creeping.path.pending.push_back(hotDeep);
        creeping.path.pending.push_back(rearStub);
        p.tectonics.underthrust.push_back(creeping);
        p.ledger.slabWater += hotDeep.intake.material.buriedWater;
        p.ledger.initialBasalt += hotDeep.intake.material.basalt + rearStub.intake.material.basalt;
        p.ledger.waterInventory += hotDeep.intake.material.buriedWater;
        const double basBefore = p.crust.basalt[0];
        std::vector<double> comp(g.edges.size(), 0.0), locClose(g.edges.size(), 0.0);
        comp[size_t(e0)] = 5.0e12;
        locClose[size_t(e0)] = 5.0e-5;
        tectonics::subductCrust(planet::planetSubductionContext(p), 1.0e6, nullptr, comp, {}, {}, locClose);
        require(p.crust.basalt[0] < basBefore && p.tectonics.underthrust.empty(),
                "van Hunen & Allen (2011) / Duretz et al. (2011): creeping low-Peclet fed slab thermally breaks off");
        require(tectonics::rockBudgetError(planet::planetRockBudgetInput(p)) < 1.0e-12
                && planet::waterBudgetError(p) < 1.0e-12,
                "creeping low-Peclet slab breakoff conserves rock and water budgets to < 1e-12");
    }

    //    (b) Staged trench rotating into >79 deg strike-slip transform stops feeding (Lallemand et al. 2005).
    {
        auto p = planet::evolvePlanet(42, 0.0, grid::PlanetaryGridSpec::fromLevels(2, 2, 4));
        const auto& g = *p.grid;
        const size_t n = size_t(g.cells);
        p.state.magmaOceanClosed = true;
        p.state.mantlePotentialKelvin = 1580.0;
        p.climate.surfaceKelvin = 288.0;
        p.state.surfaceThermalResponse = 0.0;
        p.state.lithosphereM = 80'000.0;
        p.lid.solidLid.assign(n, 80'000.0f);
        p.lid.velocity.assign(n, geometry::Vec3{});
        p.crust.magmaShare.assign(n, 0.0f);
        p.crust.felsic.assign(n, 0.0);
        p.crust.basalt.assign(n, 0.0);
        for (size_t i = 0; i < n; ++i) p.crust.basalt[i] = 7'000.0 * g.area[i];
        const int e0 = g.cellEdges[0][0];
        const auto& edge0 = g.edges[size_t(e0)];
        const int over0 = edge0.left == 0 ? edge0.right : edge0.left;
        p.crust.felsic[size_t(over0)] = 35'000.0 * g.area[size_t(over0)];
        const geometry::Vec3 towardOver = edge0.normal * (edge0.left == 0 ? 1.0 : -1.0);
        const geometry::Vec3 tangent = normalized(cross(g.centre[0], towardOver));
        p.lid.velocity[0] = towardOver * 0.005 + tangent * 0.05; // 84 deg obliquity strike-slip
        p.tectonics.damage.assign(n, 0.8f);
        p.tectonics.underthrust.clear();
        tectonics::SlabPathContact staged{};
        staged.donor = 0;
        staged.edge = e0;
        staged.path.signedAttachedKg = 5.0e18;
        tectonics::SlabPathParcel cold{};
        cold.nearM = 0.0;
        cold.farM = 50'000.0;
        cold.intake.thermalThicknessM = 80'000.0;
        cold.intake.basaltKelvin = 600.0;
        cold.intake.basaltTemperatureSpanK = 200.0;
        cold.intake.material.basalt = 1.0e12;
        staged.path.pending.push_back(cold);
        p.tectonics.underthrust.push_back(staged);
        const double basBefore = p.crust.basalt[0];
        std::vector<double> comp(g.edges.size(), 0.0), locClose(g.edges.size(), 0.0);
        comp[size_t(e0)] = 5.0e12;
        locClose[size_t(e0)] = 0.005;
        tectonics::subductCrust(planet::planetSubductionContext(p), 1.0e6, nullptr, comp, {}, {}, locClose);
        require(p.crust.basalt[0] == basBefore,
                "Lallemand et al. (2005): staged trench rotating into >79 deg strike-slip transform stops feeding");
    }

    //    (c) Metric contactSecondRing cutoff (<= 250 km; Watts 2001): zero 2nd-ring flank leakage on L5.
    {
        const auto g5 = grid::makeIcoGrid(5);
        const auto geom5 = rheology::prepareLidMomentumGeometry(g5, nullptr);
        int secondRingTrisL5 = 0;
        for (const auto& sr : geom5->contactSecondRing) secondRingTrisL5 += int(sr.count[0]) + int(sr.count[1]);
        require(secondRingTrisL5 == 0,
                "metric 250 km flexural stress horizon eliminates 480 km 2nd-ring flank compression leakage on L5");
    }

    //    (d) Dynamic slab dip propagates through ArcSupply into England & Wilkins (2004) arc melt supply.
    {
        auto pArc = planet::evolvePlanet(42, 0.0, grid::PlanetaryGridSpec::fromLevels(2, 2, 4));
        const size_t n = size_t(pArc.grid->cells);
        pArc.state.mantlePotentialKelvin = 1600.0;
        pArc.climate.surfaceKelvin = 288.0;
        pArc.state.surfaceThermalResponse = 0.0;
        pArc.lid.solidLid.assign(n, 60'000.0f);
        pArc.lid.divergence.assign(n, 0.0f);
        pArc.crust.felsic.assign(n, 0.0);
        pArc.crust.basalt.assign(n, 7'000.0 * pArc.grid->area[0]);
        pArc.crust.sediment.assign(n, 0.0);
        pArc.crust.basaltSediment.assign(n, 0.0);
        std::fill(pArc.mantle.temp.begin(), pArc.mantle.temp.end(), 0.0);
        std::fill(pArc.mantle.divergence.begin(), pArc.mantle.divergence.end(), 0.0);
        const double activeLT = 1.0e10;
        const tectonics::ArcSupply shallowArc{1.0e13, 2.0e11, 0.04 * activeLT, activeLT, petrology::SlabDefaultDipRad * activeLT};
        const tectonics::ArcSupply steepArc{1.0e13, 2.0e11, 0.04 * activeLT, activeLT, (std::numbers::pi * 0.25) * activeLT};
        const auto mShallow = magmatism::mantleMeltSupply(planet::planetMeltSupplyContext(pArc), 0, shallowArc, 1.0e6);
        const auto mSteep = magmatism::mantleMeltSupply(planet::planetMeltSupplyContext(pArc), 0, steepArc, 1.0e6);
        require(mSteep.arcVolume > mShallow.arcVolume,
                "England & Wilkins (2004): steeper dynamic slab dip produces hotter corner flow and higher arc melt");
    }
}

} // namespace

void testTectonicsBenchmarks() {
    checkCloosGeothermAndSchuttLesher();
    checkSlabGeometryFlexureAndRT();
    checkAthySedimentScrapingAndMegathrustSymmetry();
    checkWave6SlabGuideOuterRiseAndPullApart();
    std::cout << "  [Papers] TectonicsBenchmarks PASS (Cloos93, JM15, SL06, Wu08, Watts01, CM97, Elsasser69, Bott93, Mann83)\n";
}
