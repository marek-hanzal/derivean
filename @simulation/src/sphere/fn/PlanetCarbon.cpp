// Cohesive global carbon-calcium cycle (380 lines): magma-ocean CO2 degassing,
// kinetic marine carbonate precipitation/burial, ice-lid gating and Urey decarbonation.
#include "sphere/fn/PlanetCarbon.hpp"

#include "core/fn/Exact.hpp"
#include "core/fn/RootFind.hpp"
#include "geometry/constant/Sphere.hpp"
#include "hydrology/constant/Water.hpp"
#include "planet/constant/Scale.hpp"
#include "sphere/fn/CarbonChemistry.hpp"
#include "sphere/fn/CarbonWeathering.hpp"
#include "sphere/fn/MantleWater.hpp"
#include "sphere/fn/PlanetHeat.hpp"
#include "sphere/fn/WaterPhase.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numbers>

namespace derivean::sim {
namespace {

constexpr double Area = 4.0 * std::numbers::pi * PlanetRadius * PlanetRadius;
constexpr double PaPerBar = 1e5;
constexpr double CarbonMolPerBar = PaPerBar * Area / (Gravity * CarbonDioxideMolarKg);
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
    return sign * illinoisRoot(low, high, fLow, fHigh, residual, 48, tol);
}

} // namespace

void seedPlanetCarbon(SpherePlanet& planet) {
    auto& carbon = planet.carbon;
    carbon = {};
    const double potential = planet.state.mantlePotentialKelvin;
    const double melt = mantleMeltMassKgM2(potential);
    const double mantleMass = Area * (melt + mantleSolidMassKgM2(potential));
    carbon.mantleMol = mantleMass * MantleCarbonDioxideMassFraction / CarbonDioxideMolarKg;
    carbon.equilibratingMol = MagmaDegassingMantleShare * melt * MantleCarbonDioxideMassFraction / CarbonToColumnMass;
    carbon.inventoryMol = atmosphericCarbonMol(planet) + carbon.mantleMol;
    carbon.silicateCalciumMol = MaficCaMolM3 * planet.ledger.initialBasalt
        + FelsicCaMolM3 * planet.ledger.initialFelsic;
    carbon.calciumInventoryMol = carbon.silicateCalciumMol;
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
        const double oldSolid = MagmaDegassingMantleShare * mantleSolidMassKgM2(planet.state.mantlePotentialKelvin);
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
    planet.state.co2Bar = gasKgM2 * Gravity / PaPerBar;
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
                       + shallowSlabCarbonMol(planet);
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

double basaltCarbonCapacityMolPerKg(double pressurePa) {
    // Dixon et al. (1995) 0.5 ppm CO₂ at 1 bar and 1200 °C with real-gas supercritical CO₂
    // fugacity φ(P, T) from modified Redlich-Kwong hard-sphere covolume (Kerrick & Jacobs 1981;
    // Stolper & Holloway 1988; Pan et al. 1991). Because b_CO2 (29.7 cm³/mol) > ΔV_melt (23 cm³/mol),
    // f_CO2(P) * exp(-ΔV (P - P0)/(RT)) rises monotonically across crustal & upper-mantle pressures
    // without the ideal-gas turnover artifact above 0.53 GPa.
    constexpr double RT = 8.31446261815324 * 1473.15;
    constexpr double DeltaV = 23.0e-6; // m³/mol partial molar volume of carbonate in basalt melt
    constexpr double BCo2 = 29.7e-6;   // m³/mol MRK supercritical CO₂ repulsive covolume
    const double p = std::max(0.0, pressurePa);
    const double dp = std::max(0.0, p - PaPerBar);
    // Real-gas ln(φ_CO2) = b*P/(RT) - a_eff * ln(1 + b*P/(RT)) (smooth MRK fugacity approximation
    // valid 1 bar .. 5 GPa at 1473 K).
    const double y = BCo2 * dp / RT;
    const double lnPhi = y - 0.18 * exact::log1p(y);
    const double exponent = std::clamp(lnPhi - (DeltaV * dp) / RT, -4.0, 6.0);
    const double dissolvedMassFraction = 0.5e-6 * (p / PaPerBar) * exact::exp(exponent);
    return dissolvedMassFraction / CarbonDioxideMolarKg;
}

void emitMantleCarbon(SpherePlanet& planet, double emittedMol) {
    const double emitted = std::min(planet.carbon.mantleMol, emittedMol);
    if (emitted <= 0.0) return;
    // The shallow extraction uses the bulk mantle concentration.
    planet.carbon.equilibratingMol *= 1.0 - emitted / planet.carbon.mantleMol;
    planet.carbon.mantleMol -= emitted;
    addAtmosphericCarbon(planet, emitted);
}

void stepSlabCarbon(SpherePlanet& planet, double sinkingFraction, double drainedFraction) {
    auto& carbon = planet.carbon;
    const double drained = carbon.slabMol * drainedFraction;
    const double sinking = carbon.carbonateMol * sinkingFraction;
    carbon.carbonateMol -= sinking;
    carbon.slabMol += sinking - drained;
    // Model a mixed slab and upper-plate reservoir. Approximate the share
    // leaving it through arc and diffuse emissions (Kelemen and Manning 2015, credits/planet.md).
    constexpr double SurfaceReturn = 0.5;
    const double released = drained * SurfaceReturn;
    carbon.silicateCalciumMol += drained;
    carbon.mantleMol += drained - released;
    if (released > 0.0) addAtmosphericCarbon(planet, released);
}

void stepPlanetCarbon(SpherePlanet& planet, double dtYears, Workers* workers) {
    auto& carbon = planet.carbon;
    if (carbon.inventoryMol <= 0.0) return;

    // High-temperature Urey thermal decarbonation (CaCO₃ + SiO₂ -> CaSiO₃ + CO₂) above 900 K
    // during runaway Venus / Red Giant heating returns buried and surface carbonate to the air.
    if (dtYears > 0.0 && planet.surfaceKelvin > 900.0) {
        const double totalCarb = carbon.carbonateMol + carbon.buriedCarbonateMol;
        if (totalCarb > 0.0) {
            const double excessK = std::min(planet.surfaceKelvin - 900.0, 600.0);
            const double tauYr = 2.0e7 * exact::exp(-excessK / 75.0);
            const double frac = -exact::expm1(-dtYears / std::max(1.0e4, tauYr));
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
    const double steam = vaporWaterVolume(planet) * LiquidEquivalentDensity / Area;
    const double oxygenWeight = planet.state.oxygenBar * PaPerBar;
    const double marineWater = std::max(0.0, planet.surfaceWater - planet.freshwaterVolume);
    const double waterKg = marineWater * LiquidEquivalentDensity;

    // Estimate sea-ice cover fraction gating air-sea CO₂ exchange (Snowball Earth ice lid)
    // strictly from committed geometry & climate state (never publish-only planet.seaIce)
    // to preserve bit-exact seek determinism.
    double seaIceFrac = 0.0;
    if (waterKg > 0.0) {
        const double tFreeze = std::clamp(273.15 - 0.054 * std::max(0.0, planet.salinity), 252.0, 273.15);
        const double spanT = std::clamp((planet.surfaceKelvin - 270.0) / 100.0, 0.0, 1.0);
        const double span = std::lerp(36.0, 20.0, spanT * spanT * (3.0 - 2.0 * spanT));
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
                const double cosLatSq = std::max(0.0, 1.0 - z * z);
                const double tBin = planet.surfaceKelvin + span * (cosLatSq - 2.0 / 3.0);
                wetA += a;
                iceA += a * smoothIce((tFreeze - tBin) / 10.0);
            }
            if (wetA > 0.0) seaIceFrac = std::clamp(iceA / wetA, 0.0, 1.0);
        } else {
            double iceSum = 0.0;
            for (int b = 0; b < 16; ++b) {
                const double s = (double(b) + 0.5) / 16.0;
                const double tBin = planet.surfaceKelvin + span * ((1.0 - s * s) - 2.0 / 3.0);
                iceSum += smoothIce((tFreeze - tBin) / 10.0);
            }
            seaIceFrac = iceSum / 16.0;
        }
    }
    const double openSeaFrac = std::max(0.0, 1.0 - seaIceFrac);
    const double lidT = std::clamp((openSeaFrac - 0.01) / 0.05, 0.0, 1.0);
    const double lidOpen = lidT * lidT * (3.0 - 2.0 * lidT);

    // Under a sealed Snowball ice lid (openSeaFrac <= 0.01) during geological time evolution,
    // air-sea gas exchange is blocked so volcanic CO₂ accumulates in the atmosphere and
    // buried continental limestone cannot neutralize it. Across 0.01..0.06 openSeaFrac,
    // lidOpen ramps C¹-smoothly from 0 to 1 without a discontinuous step.
    if (dtYears > 0.0 && waterKg > 0.0 && lidOpen <= 0.0) {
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
        const CarbonWeatheringCache weatheringCache = carbon.silicateCalciumMol > 0.0 && mobile > 0.0
            ? prepareCarbonWeathering(planet, workers) : CarbonWeatheringCache{};
        for (int step = 0; step < substeps; ++step) {
            if (step > 0 && mobile > 0.0) {
                // Track CO₂ greenhouse temperature drift across carbon substeps (~3.5 K per e-folding).
                const double curCo2Bar = std::max(1.0e-7, solution.atmosphereMol / CarbonMolPerBar);
                const double dT = std::clamp(3.5 * exact::log(curCo2Bar / initialCo2Bar), -40.0, 40.0);
                stepTempK = std::clamp(planet.surfaceKelvin + dT, 200.0, std::max(280.0, planet.state.boilingKelvin));
                ocean = makeOcean(stepTempK);
                solution = equilibrate(carbon.dissolvedCalciumMol);
            }
            if (mobile > 0.0 && carbon.silicateCalciumMol > 0.0) {
                const auto pressures = gasPressures({solution.atmosphereMol * PaPerBar / CarbonMolPerBar, oxygenWeight}, steam);
                const double cations = weatherableCationsMol(weatheringCache, pressures.carbonPa, solution.pH, effSubDt);
                // Carbonic weathering converts two CO₂ into bicarbonate per Ca (Kojima et al. 1997).
                const double acidCapacity = 0.5 * (solution.atmosphereMol + solution.aqueousCo2Mol);
                const double weathered = std::min({cations, carbon.silicateCalciumMol, acidCapacity});
                carbon.silicateCalciumMol -= weathered;
                carbon.dissolvedCalciumMol += weathered;
                if (weathered > 0.0) solution = equilibrate(carbon.dissolvedCalciumMol);
            }
            // Kinetic carbonate precipitation P = k_p (Ω - 1)^n (Zhong & Mucci 1989; Zeebe & Westbroek 2003)
            // bounded by equilibrium calciteExtent; dissolution acts ONLY on reactive marine carbonateMol
            // (never buriedCarbonateMol) and scales with openSeaFrac.
            const double eqExtent = calciteExtent(ocean, solution, mobile, carbon.dissolvedCalciumMol, carbon.carbonateMol);
            double extent = 0.0;
            if (eqExtent > 0.0) {
                const double excessOmega = std::max(0.0, solution.calciteSaturation - 1.0);
                const double rateFrac = -exact::expm1(-effSubDt * 2.0e-5 * exact::pow(excessOmega, 0.7));
                extent = eqExtent * std::clamp(rateFrac, 0.0, 1.0);
            } else if (eqExtent < 0.0 && openSeaFrac > 0.0) {
                const double undersat = std::max(0.0, 1.0 - solution.calciteSaturation);
                const double rateFrac = -exact::expm1(-effSubDt * 5.0e-6 * undersat * openSeaFrac);
                extent = eqExtent * std::clamp(rateFrac, 0.0, 1.0);
            }
            if (extent != 0.0) {
                mobile -= extent;
                carbon.dissolvedCalciumMol -= extent;
                carbon.carbonateMol += extent;
                solution = equilibrate(carbon.dissolvedCalciumMol);
            }
            // Reversible two-compartment diagenetic burial (tau ~ 80 Myr / felsicMaturity) balanced
            // against tectonic uplift & sedimentary exhumation (tau ~ 320 Myr / felsicMaturity;
            // Veizer & Jansen 1985; Berner 2004). Conserves carbonateMol + buriedCarbonateMol exactly
            // while preventing a one-way carbon trap over 4.6 Gyr.
            const double totalCarbPool = carbon.carbonateMol + carbon.buriedCarbonateMol;
            if (totalCarbPool > 0.0 && planet.state.felsicMaturity > 0.0) {
                const double kBury = (0.5 * planet.state.felsicMaturity) / 40.0e6;
                const double kExhume = (0.5 * planet.state.felsicMaturity) / 160.0e6;
                const double kSum = kBury + kExhume;
                const double eqBuried = totalCarbPool * (kBury / kSum);
                const double nextBuried = eqBuried + (carbon.buriedCarbonateMol - eqBuried) * exact::exp(-effSubDt * kSum);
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
    if (dtYears > 0.0 && waterKg > 0.0 && lidOpen < 1.0) {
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
