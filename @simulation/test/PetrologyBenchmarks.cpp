// Quantitative paper-truth benchmarks for @simulation/src/petrology/ (Wave 1).
// Every assertion locks published equation values from docs/credits/planet.md so
// unverified tuning or formula regressions fail immediately in the < 10 s fast loop.
#include "core/fn/Exact.hpp"
#include "magmatism/fn/MeltSupplyInternal.hpp"
#include "petrology/constant/Crust.hpp"
#include "petrology/constant/Silicate.hpp"
#include "petrology/fn/ArcFractionation.hpp"
#include "petrology/fn/ArcPetrology.hpp"
#include "petrology/fn/ArcWedge.hpp"
#include "physics/constant/Earth.hpp"
#include "petrology/fn/BasaltCarbonSolubility.hpp"
#include "petrology/fn/CrustFluidDarcy.hpp"
#include "petrology/fn/CrustHydration.hpp"
#include "petrology/fn/CrustPetrology.hpp"
#include "petrology/fn/DikeAscent.hpp"
#include "petrology/fn/FelsicChannelProfile.hpp"
#include "petrology/fn/FelsicCreep.hpp"
#include "petrology/fn/MaficReaction.hpp"
#include "petrology/fn/MagmaticWater.hpp"
#include "petrology/fn/MeltHeat.hpp"
#include "petrology/fn/SedimentCompaction.hpp"
#include "petrology/fn/SedimentMelting.hpp"
#include "petrology/fn/SlabCarbonate.hpp"
#include "petrology/fn/SlabDehydration.hpp"
#include "petrology/fn/TephraFall.hpp"

#include <cmath>
#include <cstdlib>
#include <iostream>
#include <numbers>

using namespace derivean;

namespace {

void require(bool condition, const char* message) {
    if (condition) return;
    std::cerr << "PetrologyBenchmarks failed: " << message << '\n';
    std::exit(1);
}

void requireNear(double got, double expected, double relTol, const char* label) {
    const double scale = std::max(1.0e-30, std::abs(expected));
    const double relErr = std::abs(got - expected) / scale;
    if (relErr <= relTol) return;
    std::cerr << "PetrologyBenchmarks failed [" << label << "]: got=" << got
              << " expected=" << expected << " relErr=" << relErr << " tol=" << relTol << '\n';
    std::exit(1);
}

void checkGiordanoBasaltViscosity() {
    // Giordano, Russell & Dingwell (2008, EPSL 271, Table 1) on Gale et al. (2013) ALL-MORB.
    requireNear(petrology::basaltMeltViscosityPaS(1323.15, 0.0), 1275.0865, 1.0e-4, "GRD08 MORB 1050C dry");
    requireNear(petrology::basaltMeltViscosityPaS(1323.15, 1.0), 118.9344, 1.0e-4, "GRD08 MORB 1050C 1wt%");
    requireNear(petrology::basaltMeltViscosityPaS(1323.15, 3.0), 39.8242, 1.0e-4, "GRD08 MORB 1050C 3wt%");
    requireNear(petrology::basaltMeltViscosityPaS(1473.15, 0.0), 58.5742, 1.0e-4, "GRD08 MORB 1200C dry");
    requireNear(petrology::basaltMeltViscosityPaS(1473.15, 3.0), 5.2118, 1.0e-4, "GRD08 MORB 1200C 3wt%");
    requireNear(petrology::basaltMeltViscosityPaS(1473.15, 5.0), 3.4534, 1.0e-4, "GRD08 MORB 1200C 5wt%");
}

void checkKatzPeridotiteAndArcPetrology() {
    // Katz, Spiegelman & Langmuir (2003, G3 4(9), 1073) Table 2 & Eqs. 1-19.
    const auto c1 = petrology::dryPeridotiteCurve(1.0e9);
    requireNear(c1.solidus, 1486.65, 1.0e-5, "Katz03 T_sol(1 GPa)");
    requireNear(c1.lherzoliteSpan, 338.30, 1.0e-5, "Katz03 T_lhz-T_sol(1 GPa)");
    requireNear(c1.cpxOutFraction, 0.15 / 0.58, 1.0e-6, "Katz03 F_cpx(1 GPa)");
    requireNear(c1.cpxOut, 1623.9721, 1.0e-4, "Katz03 T_cpxOut(1 GPa)");
    requireNear(c1.liquidus, 2096.15, 1.0e-5, "Katz03 T_liq(1 GPa)");

    const auto c2 = petrology::dryPeridotiteCurve(2.0e9);
    requireNear(c2.solidus, 1604.25, 1.0e-5, "Katz03 T_sol(2 GPa)");
    requireNear(c2.cpxOutFraction, 0.15 / 0.66, 1.0e-6, "Katz03 F_cpx(2 GPa)");
    requireNear(c2.liquidus, 2135.15, 1.0e-5, "Katz03 T_liq(2 GPa)");

    requireNear(petrology::hydrousPeridotiteWaterSatWtPercent(1.0e9), 13.0, 1.0e-6, "Katz03 X_sat(1 GPa)");
    requireNear(petrology::hydrousPeridotiteWaterSatWtPercent(2.0e9), 20.188599, 1.0e-5, "Katz03 X_sat(2 GPa)");
    requireNear(petrology::hydrousPeridotiteSolidusShiftK(1.0), 43.0, 1.0e-6, "Katz03 dT(1 wt%)");
    requireNear(petrology::hydrousPeridotiteSolidusShiftK(4.0), 121.622366, 1.0e-5, "Katz03 dT(4 wt%)");

    const auto m1 = petrology::hydrousMantleMelting(1.0e9, 1573.15, 0.002);
    requireNear(m1.dry, 0.129292, 5.0e-4, "Katz03 dry F(1 GPa, 1300C)");
    requireNear(m1.wet, 0.224452, 5.0e-4, "Katz03 wet F(1 GPa, 1300C, 0.2wt%)");
    const auto m2 = petrology::hydrousMantleMelting(2.0e9, 1773.15, 0.0);
    requireNear(m2.dry, 0.269134, 5.0e-4, "Katz03 harzburgite F(2 GPa, 1500C)");

    requireNear(petrology::peridotiteDepletionShiftK(0.17), 0.0, 1.0e-12, "Nielsen04 fertile shift");
    requireNear(petrology::peridotiteDepletionShiftK(0.085), 40.874317, 1.0e-5, "Nielsen04 50% depleted");
    requireNear(petrology::peridotiteDepletionShiftK(0.0), 90.120482, 1.0e-5, "Nielsen04 100% depleted");

    // Nandedkar et al. (2014) / Ulmer et al. (2018) arc differentiation.
    const auto f04 = petrology::arcFractionation(0.4e9);
    const auto f07 = petrology::arcFractionation(0.7e9);
    const auto f10 = petrology::arcFractionation(1.0e9);
    requireNear(f04.liquidShare, 0.206673, 1.0e-4, "Nandedkar14 0.4 GPa liquid");
    requireNear(f07.liquidShare, 0.322469, 1.0e-4, "Nandedkar14 0.7 GPa liquid");
    requireNear(f10.liquidShare, 0.264426, 1.0e-4, "Ulmer18 1.0 GPa liquid");
    requireNear(f10.deepCumulateShare, 0.5687885, 1.0e-4, "Ulmer18 1.0 GPa deep cumulate");

    // McKenzie (1969) / England & Wilkins (2004) §3.2 & Eq. A47 planar mantle-wedge corner flow
    // with radial distance r = aperture / sin(dip) measured from the mantle-wedge corner.
    const double dip45 = std::numbers::pi * 0.25;
    const auto wFast = petrology::arcCornerFlow(30'000.0, 0.20 * 1.0e10, 1.0e10, dip45);
    requireNear(wFast.solidM3, 8.279826e12, 1.0e-4, "McKenzie69 45deg fast solidM3");
    requireNear(wFast.coreDepthM, 30'000.0 / std::sqrt(3.0), 1.0e-5, "England04 45deg coreDepth");
    const auto wZeroLidFast = petrology::arcCornerFlow(100'000.0, 0.20 * 1.0e10, 1.0e10, dip45);
    requireNear(wZeroLidFast.thermalShare, 1.0, 1.0e-6, "England04 45deg zero-lid supercritical thermalShare");
    const auto wZeroLidSlow = petrology::arcCornerFlow(100'000.0, 0.05 * 1.0e10, 1.0e10, dip45);
    requireNear(wZeroLidSlow.thermalShare, 0.818179, 5.0e-4, "England04 45deg zero-lid 5cm/yr thermalShare");
    const auto wCornerSlow = petrology::arcCornerFlow(30'000.0, 0.05 * 1.0e10, 1.0e10, dip45);
    requireNear(wCornerSlow.thermalShare, 0.578694, 5.0e-4, "England04 45deg 30km-aperture 5cm/yr thermalShare");
    // DeRivean circular-arc tangent dip (game geometry choice: min(72 deg, 2 * chordDip)):
    // default arcCornerFlow(..., 0.0) matches explicit wedge-corner distance r = aperture / sin(dip) bit-exact.
    const double defWedgeDip = petrology::subArcWedgeDipRad(petrology::SlabDefaultDipRad);
    requireNear(defWedgeDip, 2.0 * petrology::SlabDefaultDipRad, 1.0e-12, "circular-arc terminal tangent dip");
    requireNear(petrology::subArcWedgeDipRad(petrology::SlabMaxDipRad),
                petrology::SlabMaxDipRad, 1.0e-12, "Lallemand05 72deg sub-arc dip cap");
    const double defCornerR = 30'000.0 / core::exact::sin(defWedgeDip);
    const auto wDefZero = petrology::arcCornerFlow(30'000.0, 0.05 * 1.0e10, 1.0e10, 0.0);
    const auto wDefExp = petrology::arcCornerFlow(30'000.0, 0.05 * 1.0e10, 1.0e10, defWedgeDip, defCornerR);
    require(wDefZero.solidM3 == wDefExp.solidM3 && wDefZero.coreDepthM == wDefExp.coreDepthM
            && wDefZero.thermalShare == wDefExp.thermalShare,
            "England & Wilkins (2004): default arcCornerFlow matches wedge-corner r = aperture/sin(dip) bit-exact");
    requireNear(wDefZero.thermalShare, 0.592053665, 1.0e-6, "England04 baseline 30km-aperture 5cm/yr thermalShare");
    const auto wDefSuper = petrology::arcCornerFlow(50'000.0, 0.30 * 1.0e10, 1.0e10);
    requireNear(wDefSuper.thermalShare, 1.0, 1.0e-12, "England04 baseline 50km-aperture 30cm/yr supercritical thermalShare");
    const double shallowChord = petrology::SlabMinDipRad; // 20 deg chord -> 40 deg tangent
    const double steepChord = 35.0 * (std::numbers::pi / 180.0); // 35 deg chord -> 70 deg tangent
    const auto wCurvedShallow = petrology::arcCornerFlow(
        30'000.0, 0.05 * 1.0e10, 1.0e10, petrology::subArcWedgeDipRad(shallowChord));
    const auto wCurvedSteep = petrology::arcCornerFlow(
        30'000.0, 0.05 * 1.0e10, 1.0e10, petrology::subArcWedgeDipRad(steepChord));
    require(wCurvedShallow.thermalShare < wCurvedSteep.thermalShare,
            "steeper planar wedge has lower critical speed and hotter sub-arc core than shallow 20 deg chord");

    // Direct caller lock on production magmatism::arcMelt with non-zero overriding-plate thickness
    // (z_lid = 70 km, H_arc = 100 km, aperture = 30 km, v = 5 cm/yr, chord = 23.73 deg -> wedge dip = 47.46 deg):
    // must use wedge-corner r = 40.718 km (core T = 1141.84 K, zero melt), NOT trench-origin 248.5 km (1638.5 K).
    {
        constexpr double potentialK = 1700.0, surfaceK = 300.0, lidM = petrology::ArcDecouplingDepthM;
        constexpr double lengthTime = 1.0e10;
        tectonics::ArcSupply slowArc{};
        slowArc.water = 1.0e10;
        slowArc.sweptAreaM2 = 0.05 * lengthTime;
        slowArc.activeLengthMYears = lengthTime;
        slowArc.dipLengthMYears = petrology::SlabDefaultDipRad * lengthTime;
        double wedgeVolSlow = 0.0;
        const auto mSlow = magmatism::arcMelt(slowArc, potentialK, surfaceK, lidM, 8'000.0, 2.4e7, 101325.0, 0.20, wedgeVolSlow);
        const double coreDepthM = lidM + wDefExp.coreDepthM;
        const double adiabFactor = core::exact::exp(petrology::SilicateExpansion * physics::Gravity * coreDepthM / petrology::SilicateHeatCapacity);
        const double expectedCoreK = surfaceK + wDefExp.thermalShare * (potentialK * adiabFactor - surfaceK);
        requireNear(mSlow.potentialK * adiabFactor, expectedCoreK, 1.0e-9, "arcMelt z_lid=70km 5cm/yr uses wedge-corner r=40.7km");
        requireNear(expectedCoreK, 1141.838, 1.0e-4, "arcMelt z_lid=70km 5cm/yr core T matches England & Wilkins A47");
        require(mSlow.volume == 0.0 && wedgeVolSlow > 0.0,
                "arcMelt z_lid=70km 5cm/yr stays sub-solidus under wedge-corner r (no 248.5km trench-origin melt)");

        // Same non-zero overriding-plate geometry at fast subduction (v = 45 cm/yr, supercritical) produces positive hydrous melt.
        tectonics::ArcSupply fastArc = slowArc;
        fastArc.sweptAreaM2 = 0.45 * lengthTime;
        double wedgeVolFast = 0.0;
        const auto mFast = magmatism::arcMelt(fastArc, potentialK, surfaceK, lidM, 8'000.0, 2.4e7, 101325.0, 0.20, wedgeVolFast);
        requireNear(mFast.potentialK, potentialK, 1.0e-9, "arcMelt z_lid=70km supercritical reaches incoming adiabat");
        require(mFast.volume > 0.0 && wedgeVolFast > wedgeVolSlow,
                "arcMelt z_lid=70km fast subduction generates positive hydrous arc melt");
    }
}

void checkVolatilesHydrationAndDehydration() {
    // Dixon et al. (1995) / Duan & Zhang (2006) / Rosenthal et al. (2015) basalt CO2 solubility.
    requireNear(petrology::basaltCarbonCapacityMolPerKg(1.0e5), 1.1361054e-5, 1.0e-4, "Dixon95 CO2 1 bar");
    requireNear(petrology::basaltCarbonCapacityMolPerKg(50.0e6), 5.8084053e-3, 1.0e-4, "Dixon95 CO2 50 MPa");
    requireNear(petrology::basaltCarbonCapacityMolPerKg(100.0e6), 1.1943465e-2, 1.0e-4, "Dixon95 CO2 100 MPa");
    requireNear(petrology::batchMeltCarbonFraction(0.01), 0.94836171, 1.0e-6, "Rosenthal15 batch C F=0.01");

    // Shishkina et al. (2010) / Katz (2003) basalt H2O solubility (C1 join at 50 MPa).
    const auto satWtPct = [](double pPa) {
        const auto part = petrology::partitionMagmaticWater(1.0e6, 1.0e6, 0.0, pPa, 0.01, false);
        const double wKg = part.melt * 1000.0;
        return 100.0 * wKg / (1.0e6 + wKg); // wt% H2O in hydrous melt (total mass basis)
    };
    requireNear(satWtPct(10.0e6), 0.916270, 5.0e-4, "Shishkina10 H2O 10 MPa");
    requireNear(satWtPct(50.0e6), 2.236246, 5.0e-4, "Shishkina10 H2O 50 MPa");
    requireNear(satWtPct(200.0e6), 4.968047, 5.0e-4, "Katz03 H2O 200 MPa");
    requireNear(satWtPct(1000.0e6), 13.003097, 5.0e-4, "Katz03 H2O 1000 MPa");
    requireNear(petrology::batchMeltWaterFraction(0.10), 0.91743119, 1.0e-6, "Aubaud04 batch H2O F=0.10");

    // Ingebritsen & Manning (1999) / Lyubetskaya & Ague (2010) Darcy fluid discharge (excess = 1e4 above 5e5 pore vol).
    const petrology::CrustFluidPath fp{10'000.0, 1.0e6, 1.0e9, 100.0e6, 280.0e6};
    constexpr double PoreStockM3 = petrology::CrustFluidPorosity * 1.0e9;
    constexpr double TauS = 2.604279e7;
    requireNear(petrology::crustFluidDischargeM3(fp, PoreStockM3 + 1.0e4, TauS), 6321.2056, 1.0e-4, "Ingebritsen99 Darcy 1*tau");
    requireNear(petrology::crustFluidDischargeM3(fp, PoreStockM3 + 1.0e4, 0.5 * TauS), 3934.6934, 1.0e-4, "Ingebritsen99 Darcy 0.5*tau");

    // Alt et al. (1996) / Carlson (2003) / Becker & Fisher (2000) hydrothermal hydration.
    const auto hyd = petrology::crustHydration(30.0e6, 275.0, 1475.0, 7'000.0, 100.0, 1.0e6);
    requireNear(hyd.capacityKg, 8.97e10, 1.0e-5, "Alt96 2km basalt H2O capacity");
    requireNear(hyd.reactedFraction, 0.27060937, 1.0e-4, "Alt96 100yr reacted fraction");

    // Lan et al. (2023) slab carbonate solubility with exact IUPAC C = 0.012011 kg/mol.
    requireNear(petrology::slabCarbonateMolPerKgWater(0.5e9, 573.15), 43.8184e-6 / 0.012011, 1.0e-5, "Lan23 0.5 GPa 300C");
    requireNear(petrology::slabCarbonateMolPerKgWater(3.0e9, 873.15), 1266.0e-6 / 0.012011, 1.0e-5, "Lan23 3.0 GPa 600C");
    requireNear(petrology::slabCarbonateMolPerKgWater(5.0e9, 1073.15), 6981.6e-6 / 0.012011, 1.0e-5, "Lan23 5.0 GPa 800C");

    // Hacker (2008) MORB mineral water capacity & serpentinized (>1.5 wt%) straddling-interval dehydration.
    requireNear(*petrology::crustMineralWaterCapacityFraction(0.5e9, 573.15), 0.053, 1.0e-6, "Hacker08 0.5 GPa 300C");
    requireNear(*petrology::crustMineralWaterCapacityFraction(2.0e9, 873.15), 0.010, 1.0e-6, "Hacker08 2.0 GPa 600C");
    requireNear(*petrology::crustMineralWaterCapacityFraction(3.0e9, 973.15), 0.0003, 1.0e-6, "Hacker08 3.0 GPa 700C NAMs");
    require(!petrology::crustMineralWaterCapacityFraction(1.0e9, 950.0).has_value(), "Hacker08 suprasolidus nullopt");
    // Bug 1.2 lock: 2.0 wt% serpentinized host straddling [3.9, 4.1] GPa at 800 C must liberate ~97.5%, never 0%.
    const auto interval = petrology::crustMineralWaterInterval(3.9e9, 4.1e9, 1073.15, 1073.15);
    const double basaltM3 = 1.0e9;
    const double boundM3 = basaltM3 * (petrology::BasaltDensity / 1000.0) * petrology::SerpentiniteWaterFraction;
    const double surplus = petrology::mineralWaterSurplusM3(interval, basaltM3, boundM3);
    const double expectedSurplus = (interval.supportedShare + interval.highPressureShare) * boundM3
        - (interval.capacityFraction + interval.highPressureCap) * basaltM3 * (petrology::BasaltDensity / 1000.0);
    require(interval.supportedShare > 0.45 && interval.supportedShare < 0.55
                && interval.highPressureShare > 0.45 && interval.highPressureShare < 0.55,
            "straddling [3.9, 4.1] GPa splits ~0.5 inside Hacker table and ~0.5 on 4.0 GPa boundary continuation");
    requireNear(surplus, expectedSurplus, 1.0e-6, "serpentinized straddling slab dehydration surplus");
    require(surplus > 0.98 * boundM3, "serpentinized slab dehydrates smoothly across 4 GPa boundary without freezing");

    // External-audit P1 #2 lock: slab straddling Hacker's 4 GPa upper table limit [3.8, 4.2] GPa at 800 C
    // must be strictly idempotent under repeated fixed P-T calls AND must never freeze after prior prograde dehydration.
    {
        petrology::SlabMaficHost host{
            .basaltM3 = 1.0e6, .shallowBasaltShare = 1.0,
            .topPressurePa = 3.8e9, .basePressurePa = 4.2e9,
            .shallowWaterM3 = 45'000.0, .buriedWaterM3 = 0.0,
            .shallowFluidWaterM3 = 0.0, .buriedFluidWaterM3 = 0.0,
        };
        const petrology::SlabDehydrationStep fixedStep{
            .enteringNearM = 0.0, .enteringFarM = 0.0, .reachedNearM = 0.0, .reachedFarM = 0.0,
            .enteringKelvin = 1073.15, .enteringSpanK = 0.0, .ambientKelvin = 1073.15, .thermalExponent = 0.0,
        };
        petrology::dehydrateSlabMafic(host, fixedStep);
        const double expectedEclogiteNam = petrology::AnhydrousEclogiteWaterFraction * 1.0e6 * (petrology::BasaltDensity / 1000.0);
        const double boundAfter1 = host.shallowWaterM3;
        const double fluidAfter1 = host.shallowFluidWaterM3;
        requireNear(boundAfter1, expectedEclogiteNam, 1.0e-6, "straddling [3.8, 4.2] GPa step 1 equilibrates to 4 GPa eclogite NAM water");
        requireNear(boundAfter1 + fluidAfter1, 45'000.0, 1.0e-12, "dehydration step 1 conserves total water");
        for (int rep = 0; rep < 15; ++rep) {
            petrology::dehydrateSlabMafic(host, fixedStep);
        }
        requireNear(host.shallowWaterM3, boundAfter1, 1.0e-12, "bound water stays strictly invariant over 16 fixed P-T steps");
        requireNear(host.shallowFluidWaterM3, fluidAfter1, 1.0e-12, "fluid water stays strictly invariant over 16 fixed P-T steps");
    }
    // Prior partial dehydration inside [0.5, 4.0] GPa followed by straddling [3.7, 4.2] GPa at 800 C:
    // must NOT freeze dehydration (regression lock against crediting >4 GPa rock with pre-subduction total water).
    {
        const double w2b = petrology::BasaltDensity / 1000.0;
        petrology::SlabMaficHost host{
            .basaltM3 = 1.0e6, .shallowBasaltShare = 1.0,
            .topPressurePa = 2.5e9, .basePressurePa = 2.5e9,
            .shallowWaterM3 = 0.015 * 1.0e6 * w2b, .buriedWaterM3 = 0.0,
            .shallowFluidWaterM3 = 0.0, .buriedFluidWaterM3 = 0.0,
        };
        petrology::dehydrateSlabMafic(host, {
            .enteringNearM = 0.0, .enteringFarM = 0.0, .reachedNearM = 0.0, .reachedFarM = 0.0,
            .enteringKelvin = 625.0 + 273.15, .enteringSpanK = 0.0, .ambientKelvin = 625.0 + 273.15, .thermalExponent = 0.0,
        });
        requireNear(host.shallowWaterM3, 0.005 * 1.0e6 * w2b, 1.0e-3, "2.5 GPa 625 C partial dehydration leaves 0.5 wt%");
        host.topPressurePa = 3.7e9;
        host.basePressurePa = 4.2e9;
        petrology::dehydrateSlabMafic(host, {
            .enteringNearM = 0.0, .enteringFarM = 0.0, .reachedNearM = 0.0, .reachedFarM = 0.0,
            .enteringKelvin = 1073.15, .enteringSpanK = 0.0, .ambientKelvin = 1073.15, .thermalExponent = 0.0,
        });
        const double expectedNam = petrology::AnhydrousEclogiteWaterFraction * 1.0e6 * w2b;
        requireNear(host.shallowWaterM3, expectedNam, 1.0e-6, "post-partial-dehydration straddling 4 GPa dehydrates smoothly to eclogite NAMs");
        requireNear(host.shallowWaterM3 + host.shallowFluidWaterM3, 0.015 * 1.0e6 * w2b, 1.0e-12, "two-stage prograde dehydration conserves total water");
    }
    // Path-splitting invariance across both table boundaries (0.5 GPa entry & 4.0 GPa exit):
    // 1 step vs 10 substeps along the same P-T trajectory yields identical final bound and fluid water.
    {
        const auto runPath = [](double topPa, double basePa, double depthGainM, int substeps) {
            petrology::SlabMaficHost h{
                .basaltM3 = 1.0e6, .shallowBasaltShare = 1.0,
                .topPressurePa = topPa, .basePressurePa = basePa,
                .shallowWaterM3 = 60'000.0, .buriedWaterM3 = 0.0,
                .shallowFluidWaterM3 = 0.0, .buriedFluidWaterM3 = 0.0,
            };
            const double dz = depthGainM / double(substeps);
            for (int k = 0; k < substeps; ++k) {
                const double z0 = dz * double(k);
                const double z1 = dz * double(k + 1);
                petrology::dehydrateSlabMafic(h, {
                    .enteringNearM = z0, .enteringFarM = z0, .reachedNearM = z1, .reachedFarM = z1,
                    .enteringKelvin = 1073.15, .enteringSpanK = 0.0, .ambientKelvin = 1073.15, .thermalExponent = 0.0,
                });
            }
            return h;
        };
        // Entry across 0.5 GPa ([0.3, 0.7] -> ~[0.4, 0.8] GPa) & exit across 4.0 GPa ([3.8, 4.2] -> ~[3.9, 4.3] GPa).
        const auto enter1 = runPath(0.3e9, 0.7e9, 3'000.0, 1);
        const auto enter10 = runPath(0.3e9, 0.7e9, 3'000.0, 10);
        requireNear(enter10.shallowWaterM3, enter1.shallowWaterM3, 1.0e-12, "0.5 GPa entry 1-vs-10 substep bound invariance");
        requireNear(enter10.shallowWaterM3 + enter10.shallowFluidWaterM3, 60'000.0, 1.0e-12, "0.5 GPa entry water conservation");
        const auto exit1 = runPath(3.8e9, 4.2e9, 3'000.0, 1);
        const auto exit10 = runPath(3.8e9, 4.2e9, 3'000.0, 10);
        requireNear(exit10.shallowWaterM3, exit1.shallowWaterM3, 1.0e-12, "4.0 GPa exit 1-vs-10 substep bound invariance");
        requireNear(exit10.shallowWaterM3 + exit10.shallowFluidWaterM3, 60'000.0, 1.0e-12, "4.0 GPa exit water conservation");
    }
}

void checkCrustMeltingCreepReactionAndTephra() {
    // Sizova et al. (2015) / Jain et al. (2019) hydrated basalt TTG melting.
    const auto cm1 = petrology::crustMelt(1.0e9, 1173.15, 0.015);
    requireNear(cm1.solidusKelvin, 963.4427, 1.0e-4, "Sizova15 wet solidus 1 GPa");
    requireNear(cm1.felsicMassFraction, 0.371454, 1.0e-4, "Jain19 felsic fraction 1 GPa");
    const auto cm3 = petrology::crustMelt(3.0e9, 1323.15, 0.015);
    requireNear(cm3.felsicMassFraction, 0.40, 1.0e-6, "Rapp95 max felsic melt cap 0.40");

    // Hermann & Spandler (2008) wet pelite sediment melting.
    const auto sm = petrology::sedimentMelt(3.0e9, 1123.15, 1000.0, 500.0);
    requireNear(sm.volumeM3, 220.36345, 5.0e-4, "Hermann08 sediment melt 3 GPa 850C");
    requireNear(sm.kelvin, 1035.0046, 5.0e-4, "Hermann08 post-latent sediment T");

    // Wen et al. (2021) / Beaumont et al. (2004) power-law lower-crustal Poiseuille creep.
    const double vIso = petrology::advanceFelsicFaceM3(20.0e6, 1.0e-6, 100'000.0, 100'000.0, 10'000.0, 1100.0, 1100.0, 1.0e12);
    requireNear(vIso, 2.517409e8, 5.0e-4, "Wen21 isothermal Poiseuille flux");
    const auto prof = petrology::felsicChannelProfile(600.0, 1100.0);
    requireNear(prof.mobilityKelvin, 846.384, 5.0e-4, "Wen21 linear-geotherm mobilityK");
    requireNear(prof.transportedKelvin, 994.215, 5.0e-4, "Wen21 linear-geotherm transportedK");

    // Davies et al. (2024) / Petersen et al. (2021) mafic eclogitization & kinetic lock.
    requireNear(petrology::maficEquilibriumDensityKgM3(1.5e9, 1100.0), 3329.0, 1.0e-4, "Davies24 PerpleX 1.5 GPa");
    requireNear(petrology::maficEquilibriumDensityKgM3(2.0e9, 1100.0), 3394.0, 1.0e-4, "Davies24 PerpleX 2.0 GPa");
    requireNear(petrology::maficEffectiveDensityKgM3(2.0e9, 800.0, 0.0, false), petrology::BasaltDensity, 1.0e-6, "Dry kinetic lock at 800 K");
    requireNear(petrology::maficEffectiveDensityKgM3(2.0e9, 1100.0, 0.0, false), 3394.0, 1.0e-4, "Dry equilibrium at 1100 K");

    // Harris et al. (2007) melt cooling crust & enthalpy round-trip.
    requireNear(petrology::meltCrustDepth(3600.0), 0.042270, 5.0e-4, "Harris07 1 hr crust depth");
    const double h = petrology::meltEnthalpy(1365.0, 1270.0);
    requireNear(h, 1'681'500.0, 1.0e-6, "Harris07 melt enthalpy");
    requireNear(petrology::temperatureOfMelt(h, 1270.0), 1365.0, 1.0e-6, "Harris07 enthalpy round-trip");

    // Bug 1.3 lock: 2D wind-stretched tephra fall with vent hole must conserve exact volume = 1.0000 V.
    for (double stretchMag : {0.0, 0.5, 0.7, 0.9}) {
        petrology::Fall fall{};
        fall.volume = 1.0e9;
        fall.length = 1000.0;
        fall.hole = 400.0;
        fall.stretch = {stretchMag, 0.0};
        const auto law = petrology::fallLaw(fall);
        // Polar quadrature: r in [0, 300*L] via exponential map r = L * s / (1 - s), theta in [0, 2*pi).
        constexpr int Nr = 240, Nt = 96;
        const double dTheta = (2.0 * std::numbers::pi) / Nt;
        double vol = 0.0;
        for (int ir = 0; ir < Nr; ++ir) {
            const double u = (ir + 0.5) / Nr;
            const double du = 1.0 / Nr;
            const double denom = 1.0 - u;
            const double r = (fall.length * 4.0) * (u / denom);
            const double dr = (fall.length * 4.0) / (denom * denom) * du;
            for (int it = 0; it < Nt; ++it) {
                const double th = (it + 0.5) * dTheta;
                const core::Vec2 pos{r * std::cos(th), r * std::sin(th)};
                vol += petrology::fallThickness(fall, law, pos) * r * dr * dTheta;
            }
        }
        requireNear(vol, fall.volume, 5.0e-4, "TephraFall 2D volume conservation with hole + wind stretch");
    }
}

} // namespace

void testPetrologyBenchmarks() {
    checkGiordanoBasaltViscosity();
    checkKatzPeridotiteAndArcPetrology();
    checkVolatilesHydrationAndDehydration();
    checkCrustMeltingCreepReactionAndTephra();
    std::cout << "  [Papers] PetrologyBenchmarks PASS (GRD08, Katz03, Nandedkar14, England04, Dixon95, Shishkina10, Ingebritsen99, Alt96, Lan23, Hacker08, Sizova15, Hermann08, Wen21, Davies24, Harris07, Tephra2D)\n";
}
