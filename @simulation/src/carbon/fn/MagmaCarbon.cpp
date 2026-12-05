#include "carbon/fn/Carbon.hpp"
#include "carbon/fn/CarbonInternal.hpp"

#include "carbon/fn/CarbonWeathering.hpp"
#include "core/fn/Exact.hpp"
#include "core/fn/RootFind.hpp"
#include "mantle/fn/SilicateThermal.hpp"
#include "physics/constant/Codata.hpp"
#include "physics/constant/Earth.hpp"
#include "physics/constant/Water.hpp"
#include "radiation/fn/WaterPhase.hpp"
#include "magmatism/fn/HeatPipes.hpp"
#include "tectonics/fn/SlabPath.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

namespace derivean::carbon {
namespace {

// Primitive Bulk Silicate Earth carbon budget (~200 ppm CO₂ equivalent; Marty 2012;
// Dasgupta & Hirschmann 2010; Hirschmann 2018, credits/ctx.md). During magma-ocean
// solidification, only the oxidized upper mantle above the ~410 km (~14 GPa) olivine–
// wadsleyite / Fe⁰ diamond-saturation redox boundary (spherical-shell mass fraction
// 16.6% of the silicate mantle; Hirschmann 2012; Hier-Majumder & Hirschmann 2017)
// equilibrates with 1-bar surface solubility, leaving ~167 ppm in the solid mantle.
constexpr double MantleCarbonDioxideMassFraction = 200e-6;
constexpr double MagmaDegassingMantleShare = 0.166;

double shallowSlabCarbonMol(const CarbonView& view) {
    double moles = 0.0;
    for (const auto& contact : view.tectonics.underthrust)
        moles += tectonics::slabPathInventory(contact.path).carbonateMol;
    return moles;
}

} // namespace

void addAtmosphericCarbon(CarbonContext& ctx, double moles) {
    ctx.co2Bar += moles / CarbonMolPerBar;
    const auto boiling = radiation::surfaceBoilingPoint(
        {ctx.co2Bar * CarbonPaPerBar, ctx.oxygenBar * CarbonPaPerBar},
        ctx.vaporWaterM3 * (physics::LiquidEquivalentDensity / CarbonPlanetArea));
    ctx.surfacePressurePa = boiling.surfacePressurePa;
    ctx.boilingKelvin = boiling.boilingKelvin;
}

void stepUreyDecarbonation(CarbonContext& ctx, double dtYears) {
    // High-temperature Urey metamorphic decarbonation (CaCO₃ + SiO₂ -> CaSiO₃ + CO₂; Urey 1952;
    // Kerrick & Connolly 2001, Fig. 1: shallow crustal equilibrium T_dec ≈ 900 K). Rate follows
    // published calcite decarbonation Arrhenius kinetics (E_a = 190 kJ/mol, L'vov 2002) scaled
    // by the upper-crustal conductive heating timescale H_meta² / κ (H_meta = 15 km, κ = 10⁻⁶ m²/s;
    // Kerrick & Connolly 2001; Turcotte & Schubert 2014) and thermodynamic driving affinity (1 - T_dec / T).
    constexpr double DecarbonationOnsetK = 900.0;
    auto& carbon = ctx.carbon;
    if (!(dtYears > 0.0) || ctx.climate.surfaceKelvin <= DecarbonationOnsetK) return;
    const double totalCarb = carbon.carbonateMol + carbon.buriedCarbonateMol;
    if (!(totalCarb > 0.0)) return;
    constexpr double DecarbonationActivationJ = 190'000.0; // J/mol, calcite decarbonation (L'vov 2002)
    constexpr double DecarbonationActivationOverR = DecarbonationActivationJ / physics::MolarGasConstant;
    constexpr double MetamorphicColumnM = 15'000.0;        // m, upper-crustal carbonate column (Kerrick & Connolly 2001)
    constexpr double CrustDiffusivityM2Yr = 1.0e-6 * 31'557'600.0; // m²/yr (Turcotte & Schubert 2014)
    constexpr double ConductiveTauYr = (MetamorphicColumnM * MetamorphicColumnM) / CrustDiffusivityM2Yr;
    const double tK = ctx.climate.surfaceKelvin;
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
    addAtmosphericCarbon(ctx, released);
}

double calciteExtent(const OceanCarbonEquilibrium& ocean, CarbonSolution initial,
                     double mobile, double calcium, double calcite,
                     double closedOceanDissMol, double lidOpen) {
    if (!(ocean.calciteSolubility > 0.0)) return 0.0;
    // One mole of calcite removes one mole of DIC and calcium, and two
    // equivalents of alkalinity (Krissansen-Totton et al. 2018, credits/ctx.md).
    if (initial.calciteSaturation == 1.0) return 0.0;
    const bool precipitating = initial.calciteSaturation > 1.0;
    const double sign = precipitating ? 1.0 : -1.0;
    const bool partialLid = closedOceanDissMol >= 0.0 && lidOpen < 1.0;
    const double limit = precipitating ? std::min({mobile, calcium, partialLid ? initial.dissolvedMol : mobile}) : calcite;
    if (!(limit > 0.0)) return 0.0;
    const auto residual = [&](double distance) {
        const double extent = sign * distance, ca = calcium - extent, remMobile = mobile - extent;
        const auto eq = equilibrateOceanCarbon(ocean, remMobile, 2.0 * ca, ca);
        double sat = eq.calciteSaturation;
        if (partialLid) {
            const double actualDic = std::clamp(std::lerp(std::clamp(closedOceanDissMol - extent, 0.0, remMobile), eq.dissolvedMol, lidOpen), 0.0, remMobile);
            sat = speciateOceanCarbon(ocean, actualDic, 2.0 * ca, ca).calciteSaturation;
        }
        return sign * (sat - 1.0);
    };

    // Start at the aqueous saturation scale. Even a tiny pond can contact
    // the mixed rock reservoir, whose full stock would give a poor bracket.
    const double scale = ocean.solutionKg * std::sqrt(ocean.calciteSolubility);
    double low = 0.0, high = std::min(limit, std::max(scale, std::numeric_limits<double>::min()));
    double fLow = sign * (initial.calciteSaturation - 1.0);
    double fHigh = residual(high);
    while (fHigh > 0.0) {
        if (high >= limit) return sign * limit;
        low = high; fLow = fHigh;
        high = std::min(limit, 2.0 * high);
        fHigh = residual(high);
    }
    const double tol = std::max(1.0e-13 * high, std::numeric_limits<double>::min());
    return sign * core::illinoisRoot(low, high, fLow, fHigh, residual, 48, tol);
}

void seedCarbon(CarbonContext& ctx) {
    auto& carbon = ctx.carbon;
    carbon = {};
    const double potential = ctx.mantlePotentialKelvin;
    const double melt = mantle::mantleMeltMassKgM2(potential);
    const double mantleMass = CarbonPlanetArea * (melt + mantle::mantleSolidMassKgM2(potential));
    carbon.mantleMol = mantleMass * MantleCarbonDioxideMassFraction / chemistry::CarbonDioxideMolarKg;
    carbon.equilibratingMol = MagmaDegassingMantleShare * melt * MantleCarbonDioxideMassFraction / CarbonToColumnMass;
    carbon.inventoryMol = atmosphericCarbonMol(ctx.view()) + carbon.mantleMol;
    carbon.silicateCalciumMol = MaficCaMolM3 * ctx.initialBasalt
        + FelsicCaMolM3 * ctx.initialFelsic;
    carbon.calciumInventoryMol = carbon.silicateCalciumMol;
    // Exposed upper ~600 m reactive submarine basalt layer (Alt & Teagle 1999; Coogan & Gillis 2013;
    // Krissansen-Totton et al. 2018, Table S1; Foley 2015, Eq. 11), tracked as a subset of silicateCalciumMol.
    const double initialSeafloorCap = CarbonPlanetArea * SeafloorReactionDepthM * MaficCaMolM3 * SeafloorAlterationEfficiency;
    const double basaltCaCap = MaficCaMolM3 * ctx.initialBasalt * SeafloorAlterationEfficiency;
    carbon.reactiveSeafloorCaMol = std::min({carbon.silicateCalciumMol, basaltCaCap, initialSeafloorCap});
}

MagmaCarbonPartition magmaCarbonAt(const CarbonView& view, double meltKgM2) {
    const auto& carbon = view.carbon;
    if (view.magmaOceanClosed || carbon.inventoryMol <= 0.0) return {};
    // MagmOc 2.0, Eq. 4 and Table 2. Bower et al. (2019), Eq. 1 and Table 1.
    // Align the equilibrating melt mass with the oxidized upper-mantle share (0.166 above
    // the ~410 km diamond-saturation boundary; Hirschmann 2012; Hier-Majumder & Hirschmann 2017).
    constexpr double CrystalPartition = 0.002;
    constexpr double MeltSolubilityPerPa = 4.4e-12; // CO₂ mass fraction per Pa
    const double oxidizedMelt = MagmaDegassingMantleShare * meltKgM2;
    const double oxidizedPrev = MagmaDegassingMantleShare * view.equilibratingMeltKgM2;
    const double change = oxidizedMelt - oxidizedPrev;
    double accessible = carbon.equilibratingMol;
    if (change > 0.0) {
        // Remelting draws only from the oxidized upper-mantle share (16.6% above ~410 km;
        // Hirschmann 2012; Hier-Majumder & Hirschmann 2017), never the deep reduced diamond mantle.
        const double oldSolid = MagmaDegassingMantleShare * mantle::mantleSolidMassKgM2(view.mantlePotentialKelvin);
        const double unmeltedOxidized = std::max(0.0, MagmaDegassingMantleShare * carbon.mantleMol - accessible);
        if (oldSolid > 0.0)
            accessible += unmeltedOxidized * std::min(1.0, change / oldSolid);
    }
    const double exchangingRock = oxidizedMelt + CrystalPartition * std::max(0.0, -change);
    return {(atmosphericCarbonMol(view) + accessible) * CarbonToColumnMass,
            exchangingRock * MeltSolubilityPerPa,
            exchangingRock > 0.0 ? oxidizedMelt / exchangingRock : 0.0};
}

void commitMagmaCarbon(CarbonContext& ctx, double gasKgM2, double dissolvedKgM2) {
    auto& carbon = ctx.carbon;
    const double total = carbon.mantleMol + atmosphericCarbonMol(ctx.view());
    ctx.co2Bar = gasKgM2 * physics::Gravity / CarbonPaPerBar;
    carbon.mantleMol = std::max(0.0, total - atmosphericCarbonMol(ctx.view()));
    carbon.equilibratingMol = std::min(carbon.mantleMol, dissolvedKgM2 / CarbonToColumnMass);
}

double atmosphericCarbonMol(const CarbonView& view) {
    return view.co2Bar * CarbonMolPerBar;
}

double carbonBudgetError(const CarbonView& view) {
    const auto& c = view.carbon;
    const double total = atmosphericCarbonMol(view) + c.mantleMol + c.dissolvedMol
                       + c.carbonateMol + c.buriedCarbonateMol + c.slabMol
                       + shallowSlabCarbonMol(view) + magmatism::magmaticCrustCarbonMol(view.crust);
    return std::abs(total - c.inventoryMol) / std::max(1.0, c.inventoryMol);
}

double calciumBudgetError(const CarbonView& view) {
    const auto& c = view.carbon;
    const double total = c.silicateCalciumMol + c.dissolvedCalciumMol
                       + c.carbonateMol + c.buriedCarbonateMol + c.slabMol
                       + shallowSlabCarbonMol(view);
    return std::abs(total - c.calciumInventoryMol) / std::max(1.0, c.calciumInventoryMol);
}

void emitMantleCarbon(CarbonContext& ctx, double emittedMol) {
    const double emitted = std::min(ctx.carbon.mantleMol, emittedMol);
    if (emitted <= 0.0) return;
    // The shallow extraction uses the bulk mantle concentration.
    ctx.carbon.equilibratingMol *= 1.0 - emitted / ctx.carbon.mantleMol;
    ctx.carbon.mantleMol -= emitted;
    addAtmosphericCarbon(ctx, emitted);
}

void stepSlabCarbon(CarbonContext& ctx, double sinkingFraction, double drainedFraction,
                    double arcDissolvedMol, bool useFallbackReturn) {
    auto& carbon = ctx.carbon;
    const double sinkFrac = std::clamp(sinkingFraction, 0.0, 1.0);
    const double drained = carbon.slabMol * drainedFraction;
    const double sinking = carbon.carbonateMol * sinkFrac;
    carbon.carbonateMol -= sinking;
    carbon.slabMol += sinking - drained;
    // Subducting oceanic crust recycles its uncarbonated upper-basalt reactive Ca back into
    // the bulk interior silicate pool (subset of silicateCalciumMol; zero bulk Ca change).
    carbon.reactiveSeafloorCaMol *= 1.0 - sinkFrac;
    for (double& cellCa : carbon.reactiveSeafloorCaCellMol) cellCa *= 1.0 - sinkFrac;
    // When P-T slab-fluid carbonate dissolution (Lan et al. 2023) runs along SlabPath,
    // arcDissolvedMol degasses directly to the atmosphere while undissolved carbonate
    // in slabMol returns to the deep mantle (Kelemen & Manning 2015, credits/ctx.md).
    const double fallbackReleased = useFallbackReturn ? drained * 0.5 : 0.0;
    const double dissolved = std::max(0.0, arcDissolvedMol);
    carbon.silicateCalciumMol += drained + dissolved;
    carbon.mantleMol += drained - fallbackReleased;
    const double totalReleased = dissolved + fallbackReleased;
    if (totalReleased > 0.0) addAtmosphericCarbon(ctx, totalReleased);
}

void applySubductionCarbon(const tectonics::SlabCarbonLedger& ledger, const tectonics::SubductionCarbonStep& step) {
    if (!ledger.carbonateMol || !ledger.slabMol || !ledger.mantleMol
        || !ledger.reactiveSeafloorCaMol || !ledger.silicateCalciumMol) return;
    *ledger.carbonateMol -= step.shallowRemovedMol;
    const double sinkFrac = std::clamp(step.sinkingFraction, 0.0, 1.0);
    const double drained = (*ledger.slabMol) * step.drainedFraction;
    const double sinking = (*ledger.carbonateMol) * sinkFrac;
    *ledger.carbonateMol -= sinking;
    *ledger.slabMol += sinking - drained;
    *ledger.reactiveSeafloorCaMol *= 1.0 - sinkFrac;
    if (ledger.reactiveSeafloorCaCellMol) for (double& c : *ledger.reactiveSeafloorCaCellMol) c *= 1.0 - sinkFrac;
    const double fallbackReleased = step.useFallbackReturn ? drained * 0.5 : 0.0;
    const double dissolved = std::max(0.0, step.arcDissolvedMol);
    *ledger.silicateCalciumMol += drained + dissolved + step.detachedMol;
    *ledger.mantleMol += drained - fallbackReleased + step.detachedMol;
    *ledger.carbonateMol += step.reattachedMol;
    *ledger.slabMol += step.arrivingMol;
    const double totalReleased = dissolved + fallbackReleased;
    if (!(totalReleased > 0.0)) return;
    if (ledger.deferredOutgasMol) { *ledger.deferredOutgasMol += totalReleased; return; }
    if (!ledger.co2Bar || !ledger.surfacePressurePa || !ledger.boilingKelvin) return;
    *ledger.co2Bar += totalReleased / CarbonMolPerBar;
    const auto b = radiation::surfaceBoilingPoint({(*ledger.co2Bar) * CarbonPaPerBar, ledger.oxygenBar * CarbonPaPerBar},
        ledger.vaporWaterM3 * (physics::LiquidEquivalentDensity / CarbonPlanetArea));
    *ledger.surfacePressurePa = b.surfacePressurePa; *ledger.boilingKelvin = b.boilingKelvin;
}

} // namespace derivean::carbon
