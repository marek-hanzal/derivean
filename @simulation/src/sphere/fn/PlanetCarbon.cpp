// Cohesive global carbon-calcium cycle (428 lines): magma-ocean CO2 degassing,
// kinetic marine carbonate precipitation/burial, ice-lid gating and Urey decarbonation.
#include "sphere/fn/PlanetCarbon.hpp"

#include "mantle/fn/SilicateThermal.hpp"
#include "core/fn/Exact.hpp"
#include "core/fn/RootFind.hpp"
#include "geometry/constant/Sphere.hpp"
#include "physics/constant/Codata.hpp"
#include "physics/constant/Earth.hpp"
#include "physics/constant/Water.hpp"
#include "sphere/fn/CarbonChemistry.hpp"
#include "sphere/fn/CarbonWeathering.hpp"
#include "sphere/fn/MantleWater.hpp"
#include "sphere/fn/PlanetHeat.hpp"
#include "sphere/fn/SphereHeatPipes.hpp"
#include "sphere/fn/SphereOcean.hpp"
#include "radiation/fn/WaterPhase.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numbers>

namespace derivean::sim {
namespace {

constexpr double Area = 4.0 * std::numbers::pi * geometry::PlanetRadius * geometry::PlanetRadius;
constexpr double PaPerBar = 1e5;
constexpr double CarbonMolPerBar = PaPerBar * Area / (physics::Gravity * CarbonDioxideMolarKg);
constexpr double CarbonToColumnMass = CarbonDioxideMolarKg / Area;
// Primitive Bulk Silicate Earth carbon budget (~200 ppm CO₂ equivalent; Marty 2012;
// Dasgupta & Hirschmann 2010; Hirschmann 2018, credits/planet.md). During magma-ocean
// solidification, only the oxidized upper mantle above the ~410 km (~14 GPa) olivine–
// wadsleyite / Fe⁰ diamond-saturation redox boundary (spherical-shell mass fraction
// 16.6% of the silicate mantle; Hirschmann 2012; Hier-Majumder & Hirschmann 2017)
// equilibrates with 1-bar surface solubility, leaving ~167 ppm in the solid mantle.
constexpr double MantleCarbonDioxideMassFraction = 200e-6;
constexpr double MagmaDegassingMantleShare = 0.166;

void addAtmosphericCarbon(SpherePlanet& planet, double moles) {
    planet.state.co2Bar += moles / CarbonMolPerBar;
    updateSurfaceBoilingPoint(planet);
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

} // namespace

void seedPlanetCarbon(SpherePlanet& planet) {
    auto& carbon = planet.carbon;
    carbon = {};
    const double potential = planet.state.mantlePotentialKelvin;
    const double melt = mantle::mantleMeltMassKgM2(potential);
    const double mantleMass = Area * (melt + mantle::mantleSolidMassKgM2(potential));
    carbon.mantleMol = mantleMass * MantleCarbonDioxideMassFraction / CarbonDioxideMolarKg;
    carbon.equilibratingMol = MagmaDegassingMantleShare * melt * MantleCarbonDioxideMassFraction / CarbonToColumnMass;
    carbon.inventoryMol = atmosphericCarbonMol(planet) + carbon.mantleMol;
    carbon.silicateCalciumMol = MaficCaMolM3 * planet.ledger.initialBasalt
        + FelsicCaMolM3 * planet.ledger.initialFelsic;
    carbon.calciumInventoryMol = carbon.silicateCalciumMol;
    // Exposed upper ~600 m reactive submarine basalt layer (Alt & Teagle 1999; Coogan & Gillis 2013;
    // Krissansen-Totton et al. 2018, Table S1; Foley 2015, Eq. 11), tracked as a subset of silicateCalciumMol.
    const double initialSeafloorCap = Area * SeafloorReactionDepthM * MaficCaMolM3 * SeafloorAlterationEfficiency;
    const double basaltCaCap = MaficCaMolM3 * planet.ledger.initialBasalt * SeafloorAlterationEfficiency;
    carbon.reactiveSeafloorCaMol = std::min({carbon.silicateCalciumMol, basaltCaCap, initialSeafloorCap});
}

MagmaCarbonPartition magmaCarbonAt(const SpherePlanet& planet, double meltKgM2) {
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

void commitMagmaCarbon(SpherePlanet& planet, double gasKgM2, double dissolvedKgM2) {
    auto& carbon = planet.carbon;
    const double total = carbon.mantleMol + atmosphericCarbonMol(planet);
    planet.state.co2Bar = gasKgM2 * physics::Gravity / PaPerBar;
    carbon.mantleMol = std::max(0.0, total - atmosphericCarbonMol(planet));
    carbon.equilibratingMol = std::min(carbon.mantleMol, dissolvedKgM2 / CarbonToColumnMass);
}

double atmosphericCarbonMol(const SpherePlanet& planet) {
    return planet.state.co2Bar * CarbonMolPerBar;
}

namespace {

double shallowSlabCarbonMol(const SpherePlanet& planet) {
    double moles = 0.0;
    for (const auto& contact : planet.tectonics.underthrust)
        moles += slabPathInventory(contact.path).carbonateMol;
    return moles;
}

} // namespace

double carbonBudgetError(const SpherePlanet& planet) {
    const auto& c = planet.carbon;
    const double total = atmosphericCarbonMol(planet) + c.mantleMol + c.dissolvedMol
                       + c.carbonateMol + c.buriedCarbonateMol + c.slabMol
                       + shallowSlabCarbonMol(planet) + magmaticCrustCarbonMol(planet);
    return std::abs(total - c.inventoryMol) / std::max(1.0, c.inventoryMol);
}

double calciumBudgetError(const SpherePlanet& planet) {
    const auto& c = planet.carbon;
    const double total = c.silicateCalciumMol + c.dissolvedCalciumMol
                       + c.carbonateMol + c.buriedCarbonateMol + c.slabMol
                       + shallowSlabCarbonMol(planet);
    return std::abs(total - c.calciumInventoryMol) / std::max(1.0, c.calciumInventoryMol);
}

double batchMeltCarbonFraction(double melt) {
    // The bulk partition coefficient for carbon in peridotite (Rosenthal et al. 2015, credits/planet.md).
    constexpr double Partition = 0.00055;
    return melt / (Partition + (1.0 - Partition) * melt);
}

void emitMantleCarbon(SpherePlanet& planet, double emittedMol) {
    const double emitted = std::min(planet.carbon.mantleMol, emittedMol);
    if (emitted <= 0.0) return;
    // The shallow extraction uses the bulk mantle concentration.
    planet.carbon.equilibratingMol *= 1.0 - emitted / planet.carbon.mantleMol;
    planet.carbon.mantleMol -= emitted;
    addAtmosphericCarbon(planet, emitted);
}

void stepSlabCarbon(SpherePlanet& planet, double sinkingFraction, double drainedFraction,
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

void stepPlanetCarbon(SpherePlanet& planet, double dtYears, core::Workers* workers,
                      std::span<const SphereRiverExchange> stepExchange) {
    auto& carbon = planet.carbon;
    if (carbon.inventoryMol <= 0.0) return;

    // High-temperature Urey metamorphic decarbonation (CaCO₃ + SiO₂ -> CaSiO₃ + CO₂; Urey 1952;
    // Kerrick & Connolly 2001, Fig. 1: shallow crustal equilibrium T_dec ≈ 900 K). Rate follows
    // published calcite decarbonation Arrhenius kinetics (E_a = 190 kJ/mol, L'vov 2002) scaled
    // by the upper-crustal conductive heating timescale H_meta² / κ (H_meta = 15 km, κ = 10⁻⁶ m²/s;
    // Kerrick & Connolly 2001; Turcotte & Schubert 2014) and thermodynamic driving affinity (1 - T_dec / T).
    constexpr double DecarbonationOnsetK = 900.0;
    if (dtYears > 0.0 && planet.surfaceKelvin > DecarbonationOnsetK) {
        const double totalCarb = carbon.carbonateMol + carbon.buriedCarbonateMol;
        if (totalCarb > 0.0) {
            constexpr double DecarbonationActivationJ = 190'000.0; // J/mol, calcite decarbonation (L'vov 2002)
            constexpr double DecarbonationActivationOverR = DecarbonationActivationJ / physics::MolarGasConstant;
            constexpr double MetamorphicColumnM = 15'000.0;        // m, upper-crustal carbonate column (Kerrick & Connolly 2001)
            constexpr double CrustDiffusivityM2Yr = 1.0e-6 * 31'557'600.0; // m²/yr (Turcotte & Schubert 2014)
            constexpr double ConductiveTauYr = (MetamorphicColumnM * MetamorphicColumnM) / CrustDiffusivityM2Yr;
            const double tK = planet.surfaceKelvin;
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
    }

    double mobile = atmosphericCarbonMol(planet) + carbon.dissolvedMol;
    const double steam = vaporWaterVolume(planet) * physics::LiquidEquivalentDensity / Area;
    const double oxygenWeight = planet.state.oxygenBar * PaPerBar;
    const double marineWater = std::max(0.0, planet.surfaceWater - planet.freshwaterVolume);
    const double waterKg = marineWater * physics::LiquidEquivalentDensity;

    // Estimate sea-ice cover fraction gating air-sea CO₂ exchange (Snowball Earth ice lid)
    // using the shared North (1975) P₂(sin φ) temperature profile (matching SphereClimate.cpp)
    // and Budyko (1969) / Sellers (1969) 10 K seasonal-to-perennial sea-ice transition width.
    // Computed strictly from committed geometry & climate state (never publish-only planet.seaIce)
    // to preserve bit-exact seek determinism.
    double seaIceFrac = 0.0;
    if (waterKg > 0.0) {
        constexpr double SeaIceTransitionWidthK = 10.0; // K, Budyko (1969); Sellers (1969)
        const double tFreeze = radiation::seawaterFreezeKelvin(planet.salinity);
        const auto smoothIce = [](double u) {
            const double t = std::clamp(u, 0.0, 1.0);
            return t * t * (3.0 - 2.0 * t);
        };
        if (planet.grid && planet.oceanWet.size() == size_t(planet.grid->cells)) {
            double wetA = 0.0, iceA = 0.0;
            const auto& grid = *planet.grid;
            for (size_t i = 0; i < planet.oceanWet.size(); ++i) {
                if (!planet.oceanWet[i]) continue;
                const double a = grid.area[i];
                const double z = std::clamp(std::abs(grid.centre[i].z), 0.0, 1.0);
                const double cosLat = std::sqrt(std::max(0.0, 1.0 - z * z));
                const double tBin = oceanTemperatureForInsolation(cosLat, planet.surfaceKelvin);
                wetA += a;
                iceA += a * smoothIce((tFreeze - tBin) / SeaIceTransitionWidthK);
            }
            if (wetA > 0.0) seaIceFrac = std::clamp(iceA / wetA, 0.0, 1.0);
        } else {
            double iceSum = 0.0;
            for (int b = 0; b < 16; ++b) {
                const double s = (double(b) + 0.5) / 16.0;
                const double cosLat = std::sqrt(std::max(0.0, 1.0 - s * s));
                const double tBin = oceanTemperatureForInsolation(cosLat, planet.surfaceKelvin);
                iceSum += smoothIce((tFreeze - tBin) / SeaIceTransitionWidthK);
            }
            seaIceFrac = iceSum / 16.0;
        }
    }
    // Hard Snowball pack-ice lead fraction (~1% open leads; Maykut 1982; Pierrehumbert 2004)
    // ramping C¹-smoothly across a 5% open-waterbelt band (Abbot et al. 2011) to open-ocean exchange.
    constexpr double SnowballLeadFraction = 0.01;
    constexpr double WaterbeltTransitionBand = 0.05;
    const double openSeaFrac = std::max(0.0, 1.0 - seaIceFrac);
    const double lidT = std::clamp((openSeaFrac - SnowballLeadFraction) / WaterbeltTransitionBand, 0.0, 1.0);
    const double lidOpen = lidT * lidT * (3.0 - 2.0 * lidT);

    // Under a sealed Snowball ice lid (openSeaFrac <= 0.01), air-sea gas exchange is blocked
    // consistently for both dtYears > 0 and instantaneous dtYears == 0 post-event calls so
    // volcanic CO₂ accumulates in the atmosphere and cannot equilibrate through solid sea ice.
    // Across 0.01..0.06 openSeaFrac, lidOpen ramps C¹-smoothly from 0 to 1 without a cliff.
    if (waterKg > 0.0 && lidOpen <= 0.0) {
        updateSurfaceBoilingPoint(planet);
        return;
    }

    const double oldDissMol = carbon.dissolvedMol;
    // Equilibrate ocean carbonate chemistry against weathered dissolved Ca²⁺ alkalinity.
    const auto makeOcean = [&](double tempK) {
        return oceanCarbonEquilibrium(waterKg, tempK, planet.salinity, oxygenWeight, steam);
    };
    double stepTempK = planet.surfaceKelvin;
    auto ocean = makeOcean(stepTempK);
    const auto equilibrate = [&](double calcium) {
        return equilibrateOceanCarbon(ocean, mobile, 2.0 * calcium, calcium);
    };
    auto solution = equilibrate(carbon.dissolvedCalciumMol);
    if (dtYears > 0.0 && ocean.solutionKg > 0.0
        && (carbon.silicateCalciumMol > 0.0 || carbon.carbonateMol > 0.0
            || carbon.buriedCarbonateMol > 0.0 || carbon.dissolvedCalciumMol > 0.0)) {
        // Substep long geological intervals (<= 1.75 Myr) so carbonate kinetics, climate
        // temperature, and silicate weathering evolve smoothly together.
        constexpr double MaxCarbonSubstepYears = 1.75e6;
        const int substeps = std::clamp(int(std::ceil(dtYears / MaxCarbonSubstepYears)), 1, 8);
        const double subDt = dtYears / double(substeps);
        const double effSubDt = subDt * lidOpen;
        const double initialCo2Bar = std::max(1.0e-7, planet.state.co2Bar);
        const CarbonWeatheringCache weatheringCache = carbon.silicateCalciumMol > 0.0
            && (mobile > 0.0 || planet.state.ridgeMagmaKm3Yr > 0.0)
            ? prepareCarbonWeathering(planet, workers, stepExchange, dtYears) : CarbonWeatheringCache{};
        double reactiveSeafloorCa = weatheringCache.valid
            ? std::clamp(carbon.reactiveSeafloorCaMol, 0.0,
                         std::min(weatheringCache.marineReactiveCapacityMol, carbon.silicateCalciumMol))
            : std::min(carbon.reactiveSeafloorCaMol, carbon.silicateCalciumMol);
        for (int step = 0; step < substeps; ++step) {
            if (step > 0 && mobile > 0.0) {
                // CO₂ radiative forcing ΔF = 5.35 ln(C / C₀) W/m² (Myhre et al. 1998, Table 3)
                // times equilibrium climate sensitivity parameter λ₀ = 0.8 K/(W/m²) (Charney et al. 1979 / IPCC)
                // -> ΔT = 4.28 ln(C / C₀) (~3.0 K per CO₂ doubling).
                constexpr double Co2ForcingCoeffWm2 = 5.35;
                constexpr double ClimateSensitivityKPerWm2 = 0.8;
                const double curCo2Bar = std::max(1.0e-7, solution.atmosphereMol / CarbonMolPerBar);
                const double dT = std::clamp(
                    Co2ForcingCoeffWm2 * ClimateSensitivityKPerWm2 * core::exact::log(curCo2Bar / initialCo2Bar),
                    -40.0, 40.0);
                stepTempK = std::clamp(planet.surfaceKelvin + dT, 200.0, std::max(280.0, planet.state.boilingKelvin));
                ocean = makeOcean(stepTempK);
                solution = equilibrate(carbon.dissolvedCalciumMol);
            }
            if (weatheringCache.valid && carbon.silicateCalciumMol > 0.0) {
                const auto pressures = mobile > 0.0
                    ? radiation::gasPressures({solution.atmosphereMol * PaPerBar / CarbonMolPerBar, oxygenWeight}, steam)
                    : radiation::GasPressures{};
                const double stepCarbonPa = mobile > 0.0 ? pressures.carbonPa : 0.0;
                const double stepPH = mobile > 0.0 ? solution.pH : std::numeric_limits<double>::quiet_NaN();
                const CarbonWeatheringStep wStep = stepCarbonWeathering(
                    weatheringCache, reactiveSeafloorCa, stepCarbonPa, stepPH,
                    effSubDt, stepTempK - planet.surfaceKelvin);
                const double cations = wStep.landMol + wStep.marineMol;
                // Carbonic weathering converts two CO₂ into bicarbonate per Ca (Kojima et al. 1997).
                const double acidCapacity = mobile > 0.0
                    ? 0.5 * (solution.atmosphereMol + solution.aqueousCo2Mol) : 0.0;
                const double weathered = std::min({cations, carbon.silicateCalciumMol, acidCapacity});
                const double marineWeathered = cations > 0.0 ? wStep.marineMol * (weathered / cations) : 0.0;
                carbon.silicateCalciumMol -= weathered;
                carbon.dissolvedCalciumMol += weathered;
                const double maxReactive = std::min(weatheringCache.marineReactiveCapacityMol,
                                                    carbon.silicateCalciumMol);
                reactiveSeafloorCa = (weathered == cations)
                    ? std::min(wStep.nextReactiveSeafloorCaMol, maxReactive)
                    : std::clamp(reactiveSeafloorCa + wStep.marineReplenishedMol - marineWeathered,
                                 0.0, maxReactive);
                carbon.reactiveSeafloorCaMol = reactiveSeafloorCa;
                if (weathered > 0.0) solution = equilibrate(carbon.dissolvedCalciumMol);
            }
            // Kinetic seawater calcite precipitation P = k_p (Ω - 1)^n with reaction order n = 1.9
            // (Zhong & Mucci 1989, Table 2 at S = 35; Zeebe & Westbroek 2003, Eq. 2) and oceanic
            // carbonate-alkalinity residence time τ_carb = 100 kyr (Broecker & Peng 1982; Zeebe &
            // Westbroek 2003), bounded by equilibrium calciteExtent; dissolution acts ONLY on
            // reactive marine carbonateMol (never buriedCarbonateMol) and scales with openSeaFrac.
            constexpr double CalcitePrecipOrder = 1.9;        // Zhong & Mucci (1989) Table 2; Zeebe & Westbroek (2003)
            constexpr double OceanCarbonateResidenceYr = 1.0e5; // Broecker & Peng (1982); Zeebe & Westbroek (2003)
            constexpr double InvOceanCarbonateTau = 1.0 / OceanCarbonateResidenceYr;
            const double eqExtent = calciteExtent(ocean, solution, mobile, carbon.dissolvedCalciumMol, carbon.carbonateMol);
            double extent = 0.0;
            if (eqExtent > 0.0) {
                const double excessOmega = std::max(0.0, solution.calciteSaturation - 1.0);
                const double rateFrac = -core::exact::expm1(-effSubDt * InvOceanCarbonateTau * core::exact::pow(excessOmega, CalcitePrecipOrder));
                extent = eqExtent * std::clamp(rateFrac, 0.0, 1.0);
            } else if (eqExtent < 0.0 && openSeaFrac > 0.0) {
                const double undersat = std::max(0.0, 1.0 - solution.calciteSaturation);
                const double rateFrac = -core::exact::expm1(-effSubDt * InvOceanCarbonateTau * undersat * openSeaFrac);
                extent = eqExtent * std::clamp(rateFrac, 0.0, 1.0);
            }
            if (extent != 0.0) {
                mobile -= extent;
                carbon.dissolvedCalciumMol -= extent;
                carbon.carbonateMol += extent;
                solution = equilibrate(carbon.dissolvedCalciumMol);
            }
            // Reversible two-compartment diagenetic burial vs tectonic uplift & sedimentary carbonate
            // exhumation (Veizer & Jansen 1985, Table 1: sedimentary carbonate half-mass recycling age
            // t_{1/2} = 150 Myr [range 130–200 Myr] -> mean lifetime τ_exhume = t_{1/2} / ln 2 ≈ 216 Myr;
            // Berner 2004: ~80% crustal limestone / ~20% reactive marine carbonate steady partition ->
            // τ_bury = 0.25 τ_exhume ≈ 54 Myr). Conserves carbonateMol + buriedCarbonateMol exactly.
            constexpr double CarbonateHalfMassAgeYr = 150.0e6; // Veizer & Jansen (1985), Table 1
            constexpr double ExhumationTauYr = CarbonateHalfMassAgeYr / std::numbers::ln2;
            constexpr double BurialTauYr = 0.25 * ExhumationTauYr; // Berner (2004) 4:1 buried:reactive steady partition
            const double totalCarbPool = carbon.carbonateMol + carbon.buriedCarbonateMol;
            if (totalCarbPool > 0.0 && planet.state.felsicMaturity > 0.0) {
                const double kBury = planet.state.felsicMaturity / BurialTauYr;
                const double kExhume = planet.state.felsicMaturity / ExhumationTauYr;
                const double kSum = kBury + kExhume;
                const double eqBuried = totalCarbPool * (kBury / kSum);
                const double nextBuried = eqBuried + (carbon.buriedCarbonateMol - eqBuried) * core::exact::exp(-effSubDt * kSum);
                carbon.buriedCarbonateMol = std::clamp(nextBuried, 0.0, totalCarbPool);
                carbon.carbonateMol = totalCarbPool - carbon.buriedCarbonateMol;
            }
        }
    } else {
        const double extent = calciteExtent(ocean, solution, mobile, carbon.dissolvedCalciumMol, carbon.carbonateMol);
        if (extent != 0.0) {
            mobile -= extent;
            carbon.dissolvedCalciumMol -= extent;
            carbon.carbonateMol += extent;
            solution = equilibrate(carbon.dissolvedCalciumMol);
        }
    }
    if (waterKg > 0.0 && lidOpen < 1.0) {
        const double finalDissMol = std::clamp(std::lerp(oldDissMol, solution.dissolvedMol, lidOpen), 0.0, mobile);
        planet.state.co2Bar = std::max(0.0, mobile - finalDissMol) / CarbonMolPerBar;
        carbon.dissolvedMol = finalDissMol;
    } else {
        planet.state.co2Bar = solution.atmosphereMol / CarbonMolPerBar;
        carbon.dissolvedMol = solution.dissolvedMol;
    }
    carbon.oceanPH = solution.pH;
    carbon.calciteSaturation = solution.calciteSaturation;
    updateSurfaceBoilingPoint(planet);
}

} // namespace derivean::sim
