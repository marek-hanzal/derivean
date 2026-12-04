#include "carbon/fn/Carbon.hpp"
#include "carbon/fn/CarbonInternal.hpp"

#include "carbon/fn/CarbonWeathering.hpp"
#include "core/fn/Exact.hpp"
#include "core/fn/RootFind.hpp"
#include "mantle/fn/SilicateThermal.hpp"
#include "physics/constant/Codata.hpp"
#include "physics/constant/Earth.hpp"
#include "physics/constant/Water.hpp"
#include "planet/fn/PlanetWater.hpp"
#include "planet/type/Planet.hpp"
#include "radiation/fn/WaterPhase.hpp"
#include "magmatism/fn/HeatPipes.hpp"
#include "tectonics/fn/SlabPath.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

namespace derivean::carbon {
namespace {

// Primitive Bulk Silicate Earth carbon budget (~200 ppm CO₂ equivalent; Marty 2012;
// Dasgupta & Hirschmann 2010; Hirschmann 2018, credits/planet.md). During magma-ocean
// solidification, only the oxidized upper mantle above the ~410 km (~14 GPa) olivine–
// wadsleyite / Fe⁰ diamond-saturation redox boundary (spherical-shell mass fraction
// 16.6% of the silicate mantle; Hirschmann 2012; Hier-Majumder & Hirschmann 2017)
// equilibrates with 1-bar surface solubility, leaving ~167 ppm in the solid mantle.
constexpr double MantleCarbonDioxideMassFraction = 200e-6;
constexpr double MagmaDegassingMantleShare = 0.166;

double shallowSlabCarbonMol(const planet::Planet& planet) {
    double moles = 0.0;
    for (const auto& contact : planet.tectonics.underthrust)
        moles += tectonics::slabPathInventory(contact.path).carbonateMol;
    return moles;
}

} // namespace

void addAtmosphericCarbon(planet::Planet& planet, double moles) {
    planet.state.co2Bar += moles / CarbonMolPerBar;
    const auto boiling = radiation::surfaceBoilingPoint(
        {planet.state.co2Bar * CarbonPaPerBar, planet.state.oxygenBar * CarbonPaPerBar},
        planet::vaporWaterVolume(planet) * (physics::LiquidEquivalentDensity / CarbonPlanetArea));
    planet.state.surfacePressurePa = boiling.surfacePressurePa;
    planet.state.boilingKelvin = boiling.boilingKelvin;
}

void stepUreyDecarbonation(planet::Planet& planet, double dtYears) {
    // High-temperature Urey metamorphic decarbonation (CaCO₃ + SiO₂ -> CaSiO₃ + CO₂; Urey 1952;
    // Kerrick & Connolly 2001, Fig. 1: shallow crustal equilibrium T_dec ≈ 900 K). Rate follows
    // published calcite decarbonation Arrhenius kinetics (E_a = 190 kJ/mol, L'vov 2002) scaled
    // by the upper-crustal conductive heating timescale H_meta² / κ (H_meta = 15 km, κ = 10⁻⁶ m²/s;
    // Kerrick & Connolly 2001; Turcotte & Schubert 2014) and thermodynamic driving affinity (1 - T_dec / T).
    constexpr double DecarbonationOnsetK = 900.0;
    auto& carbon = planet.carbon;
    if (!(dtYears > 0.0) || planet.climate.surfaceKelvin <= DecarbonationOnsetK) return;
    const double totalCarb = carbon.carbonateMol + carbon.buriedCarbonateMol;
    if (!(totalCarb > 0.0)) return;
    constexpr double DecarbonationActivationJ = 190'000.0; // J/mol, calcite decarbonation (L'vov 2002)
    constexpr double DecarbonationActivationOverR = DecarbonationActivationJ / physics::MolarGasConstant;
    constexpr double MetamorphicColumnM = 15'000.0;        // m, upper-crustal carbonate column (Kerrick & Connolly 2001)
    constexpr double CrustDiffusivityM2Yr = 1.0e-6 * 31'557'600.0; // m²/yr (Turcotte & Schubert 2014)
    constexpr double ConductiveTauYr = (MetamorphicColumnM * MetamorphicColumnM) / CrustDiffusivityM2Yr;
    const double tK = planet.climate.surfaceKelvin;
    const double affinity = 1.0 - DecarbonationOnsetK / tK;
    const double arrheniusExp = std::min(40.0, DecarbonationActivationOverR * (1.0 / DecarbonationOnsetK - 1.0 / tK));
    const double kDecPerYr = (affinity / ConductiveTauYr) * core::exact::exp(arrheniusExp);
    const double frac = -core::exact::expm1(-dtYears * kDecPerYr);
    const double fromSurf = carbon.carbonateMol * frac;
    const double fromBuried = carbon.buriedCarbonateMol * frac;
    const double released = fromSurf + fromBuried;
    carbon.carbonateMol -= fromSurf;
    carbon.buriedCarbonateMol -= fromBuried;
    carbon.silicateCalciumMol += released;
    addAtmosphericCarbon(planet, released);
}

double calciteExtent(const OceanCarbonEquilibrium& ocean, CarbonSolution initial,
                     double mobile, double calcium, double calcite) {
    if (!(ocean.calciteSolubility > 0.0)) return 0.0;
    // One mole of calcite removes one mole of DIC and calcium, and two
    // equivalents of alkalinity (Krissansen-Totton et al. 2018, credits/planet.md).
    if (initial.calciteSaturation == 1.0) return 0.0;
    const bool precipitating = initial.calciteSaturation > 1.0;
    const double sign = precipitating ? 1.0 : -1.0;
    const double limit = precipitating ? std::min(mobile, calcium) : calcite;
    if (!(limit > 0.0)) return 0.0;
    const auto residual = [&](double distance) {
        const double extent = sign * distance;
        const double ca = calcium - extent;
        const double saturation = equilibrateOceanCarbon(ocean, mobile - extent, 2.0 * ca, ca).calciteSaturation;
        return sign * (saturation - 1.0);
    };

    // Start at the aqueous saturation scale. Even a tiny pond can contact
    // the mixed rock reservoir, whose full stock would give a poor bracket.
    const double scale = ocean.solutionKg * std::sqrt(ocean.calciteSolubility);
    double low = 0.0, high = std::min(limit, std::max(scale, std::numeric_limits<double>::min()));
    double fLow = sign * (initial.calciteSaturation - 1.0);
    double fHigh = residual(high);
    while (fHigh > 0.0) {
        if (high >= limit) return sign * limit;
        low = high;
        fLow = fHigh;
        high = std::min(limit, 2.0 * high);
        fHigh = residual(high);
    }
    const double tol = std::max(1.0e-13 * high, std::numeric_limits<double>::min());
    return sign * core::illinoisRoot(low, high, fLow, fHigh, residual, 48, tol);
}

void seedCarbon(planet::Planet& planet) {
    auto& carbon = planet.carbon;
    carbon = {};
    const double potential = planet.state.mantlePotentialKelvin;
    const double melt = mantle::mantleMeltMassKgM2(potential);
    const double mantleMass = CarbonPlanetArea * (melt + mantle::mantleSolidMassKgM2(potential));
    carbon.mantleMol = mantleMass * MantleCarbonDioxideMassFraction / chemistry::CarbonDioxideMolarKg;
    carbon.equilibratingMol = MagmaDegassingMantleShare * melt * MantleCarbonDioxideMassFraction / CarbonToColumnMass;
    carbon.inventoryMol = atmosphericCarbonMol(planet) + carbon.mantleMol;
    carbon.silicateCalciumMol = MaficCaMolM3 * planet.ledger.initialBasalt
        + FelsicCaMolM3 * planet.ledger.initialFelsic;
    carbon.calciumInventoryMol = carbon.silicateCalciumMol;
    // Exposed upper ~600 m reactive submarine basalt layer (Alt & Teagle 1999; Coogan & Gillis 2013;
    // Krissansen-Totton et al. 2018, Table S1; Foley 2015, Eq. 11), tracked as a subset of silicateCalciumMol.
    const double initialSeafloorCap = CarbonPlanetArea * SeafloorReactionDepthM * MaficCaMolM3 * SeafloorAlterationEfficiency;
    const double basaltCaCap = MaficCaMolM3 * planet.ledger.initialBasalt * SeafloorAlterationEfficiency;
    carbon.reactiveSeafloorCaMol = std::min({carbon.silicateCalciumMol, basaltCaCap, initialSeafloorCap});
}

MagmaCarbonPartition magmaCarbonAt(const planet::Planet& planet, double meltKgM2) {
    const auto& carbon = planet.carbon;
    if (planet.state.magmaOceanClosed || carbon.inventoryMol <= 0.0) return {};
    // MagmOc 2.0, Eq. 4 and Table 2. Bower et al. (2019), Eq. 1 and Table 1.
    // Align the equilibrating melt mass with the oxidized upper-mantle share (0.166 above
    // the ~410 km diamond-saturation boundary; Hirschmann 2012; Hier-Majumder & Hirschmann 2017).
    constexpr double CrystalPartition = 0.002;
    constexpr double MeltSolubilityPerPa = 4.4e-12; // CO₂ mass fraction per Pa
    const double oxidizedMelt = MagmaDegassingMantleShare * meltKgM2;
    const double oxidizedPrev = MagmaDegassingMantleShare * planet.state.equilibratingMeltKgM2;
    const double change = oxidizedMelt - oxidizedPrev;
    double accessible = carbon.equilibratingMol;
    if (change > 0.0) {
        // Remelting draws the same fraction of the formerly solid mixed stock.
        const double oldSolid = MagmaDegassingMantleShare * mantle::mantleSolidMassKgM2(planet.state.mantlePotentialKelvin);
        if (oldSolid > 0.0)
            accessible += (carbon.mantleMol - accessible) * std::min(1.0, change / oldSolid);
    }
    const double exchangingRock = oxidizedMelt + CrystalPartition * std::max(0.0, -change);
    return {(atmosphericCarbonMol(planet) + accessible) * CarbonToColumnMass,
            exchangingRock * MeltSolubilityPerPa,
            exchangingRock > 0.0 ? oxidizedMelt / exchangingRock : 0.0};
}

void commitMagmaCarbon(planet::Planet& planet, double gasKgM2, double dissolvedKgM2) {
    auto& carbon = planet.carbon;
    const double total = carbon.mantleMol + atmosphericCarbonMol(planet);
    planet.state.co2Bar = gasKgM2 * physics::Gravity / CarbonPaPerBar;
    carbon.mantleMol = std::max(0.0, total - atmosphericCarbonMol(planet));
    carbon.equilibratingMol = std::min(carbon.mantleMol, dissolvedKgM2 / CarbonToColumnMass);
}

double atmosphericCarbonMol(const planet::Planet& planet) {
    return planet.state.co2Bar * CarbonMolPerBar;
}

double carbonBudgetError(const planet::Planet& planet) {
    const auto& c = planet.carbon;
    const double total = atmosphericCarbonMol(planet) + c.mantleMol + c.dissolvedMol
                       + c.carbonateMol + c.buriedCarbonateMol + c.slabMol
                       + shallowSlabCarbonMol(planet) + magmatism::magmaticCrustCarbonMol(planet.crust);
    return std::abs(total - c.inventoryMol) / std::max(1.0, c.inventoryMol);
}

double calciumBudgetError(const planet::Planet& planet) {
    const auto& c = planet.carbon;
    const double total = c.silicateCalciumMol + c.dissolvedCalciumMol
                       + c.carbonateMol + c.buriedCarbonateMol + c.slabMol
                       + shallowSlabCarbonMol(planet);
    return std::abs(total - c.calciumInventoryMol) / std::max(1.0, c.calciumInventoryMol);
}

void emitMantleCarbon(planet::Planet& planet, double emittedMol) {
    const double emitted = std::min(planet.carbon.mantleMol, emittedMol);
    if (emitted <= 0.0) return;
    // The shallow extraction uses the bulk mantle concentration.
    planet.carbon.equilibratingMol *= 1.0 - emitted / planet.carbon.mantleMol;
    planet.carbon.mantleMol -= emitted;
    addAtmosphericCarbon(planet, emitted);
}

void stepSlabCarbon(planet::Planet& planet, double sinkingFraction, double drainedFraction,
                    double arcDissolvedMol, bool useFallbackReturn) {
    auto& carbon = planet.carbon;
    const double sinkFrac = std::clamp(sinkingFraction, 0.0, 1.0);
    const double drained = carbon.slabMol * drainedFraction;
    const double sinking = carbon.carbonateMol * sinkFrac;
    carbon.carbonateMol -= sinking;
    carbon.slabMol += sinking - drained;
    // Subducting oceanic crust recycles its uncarbonated upper-basalt reactive Ca back into
    // the bulk interior silicate pool (subset of silicateCalciumMol; zero bulk Ca change).
    carbon.reactiveSeafloorCaMol *= 1.0 - sinkFrac;
    // When P-T slab-fluid carbonate dissolution (Lan et al. 2023) runs along SlabPath,
    // arcDissolvedMol degasses directly to the atmosphere while undissolved carbonate
    // in slabMol returns to the deep mantle (Kelemen & Manning 2015, credits/planet.md).
    const double fallbackReleased = useFallbackReturn ? drained * 0.5 : 0.0;
    const double dissolved = std::max(0.0, arcDissolvedMol);
    carbon.silicateCalciumMol += drained + dissolved;
    carbon.mantleMol += drained - fallbackReleased;
    const double totalReleased = dissolved + fallbackReleased;
    if (totalReleased > 0.0) addAtmosphericCarbon(planet, totalReleased);
}

} // namespace derivean::carbon
