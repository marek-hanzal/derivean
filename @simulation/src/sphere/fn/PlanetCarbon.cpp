#include "sphere/fn/PlanetCarbon.hpp"

#include "core/fn/Exact.hpp"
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
#include <numeric>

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
    const auto reachedSaturation = [&](double distance) {
        const double extent = sign * distance;
        const double ca = calcium - extent;
        const double saturation = equilibrateOceanCarbon(ocean, mobile - extent, 2.0 * ca, ca).calciteSaturation;
        return precipitating ? saturation <= 1.0 : saturation >= 1.0;
    };

    // Start at the aqueous saturation scale. Even a tiny pond can contact
    // the mixed rock reservoir, whose full stock would give a poor bracket.
    const double scale = ocean.solutionKg * std::sqrt(ocean.calciteSolubility);
    double low = 0.0, high = std::min(limit, std::max(scale, std::numeric_limits<double>::min()));
    while (!reachedSaturation(high)) {
        if (high >= limit) return sign * limit;
        low = high;
        high = std::min(limit, 2.0 * high);
    }
    for (int i = 0; i < 52; ++i) {
        const double mid = std::midpoint(low, high);
        if (mid == low || mid == high) break;
        if (reachedSaturation(mid)) high = mid;
        else low = mid;
    }
    return sign * low;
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
    // The new solid and liquid share the candidate melt concentration.
    constexpr double CrystalPartition = 0.002;
    constexpr double MeltSolubilityPerPa = 4.4e-12; // CO₂ mass fraction per Pa
    const double change = meltKgM2 - planet.state.equilibratingMeltKgM2;
    double accessible = carbon.equilibratingMol;
    if (change > 0.0) {
        // Remelting draws the same fraction of the formerly solid mixed stock.
        const double oldSolid = mantleSolidMassKgM2(planet.state.mantlePotentialKelvin);
        if (oldSolid > 0.0)
            accessible += (carbon.mantleMol - accessible) * std::min(1.0, change / oldSolid);
    }
    const double exchangingRock = meltKgM2 + CrystalPartition * std::max(0.0, -change);
    return {(atmosphericCarbonMol(planet) + accessible) * CarbonToColumnMass,
            exchangingRock * MeltSolubilityPerPa,
            exchangingRock > 0.0 ? meltKgM2 / exchangingRock : 0.0};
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
    const double total = atmosphericCarbonMol(planet) + c.mantleMol + c.dissolvedMol + c.carbonateMol + c.slabMol
                       + shallowSlabCarbonMol(planet);
    return std::abs(total - c.inventoryMol) / std::max(1.0, c.inventoryMol);
}

double calciumBudgetError(const SpherePlanet& planet) {
    const auto& c = planet.carbon;
    const double total = c.silicateCalciumMol + c.dissolvedCalciumMol + c.carbonateMol + c.slabMol
                       + shallowSlabCarbonMol(planet);
    return std::abs(total - c.calciumInventoryMol) / std::max(1.0, c.calciumInventoryMol);
}

double batchMeltCarbonFraction(double melt) {
    // The bulk partition coefficient for carbon in peridotite (Rosenthal et al. 2015, credits/planet.md).
    constexpr double Partition = 0.00055;
    return melt / (Partition + (1.0 - Partition) * melt);
}

double basaltCarbonCapacityMolPerKg(double pressurePa) {
    // Dixon et al. (1995), 0.5 ppm CO₂ at 1 bar and 1200 °C, credits/planet.md.
    // A pure CO₂ bubble at the confining pressure gives an upper bound on retention.
    constexpr double poyntingPerPa = 23e-6 / (8.31446261815324 * 1473.15);
    const double dissolvedMassFraction = 0.5e-6 * (pressurePa / PaPerBar)
        * exact::exp(-poyntingPerPa * (pressurePa - PaPerBar));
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
    double mobile = atmosphericCarbonMol(planet) + carbon.dissolvedMol;
    const double steam = vaporWaterVolume(planet) * LiquidEquivalentDensity / Area;
    const double oxygenWeight = planet.state.oxygenBar * PaPerBar;
    const double marineWater = std::max(0.0, planet.surfaceWater - planet.freshwaterVolume);
    const auto ocean = oceanCarbonEquilibrium(marineWater * LiquidEquivalentDensity,
                                             planet.surfaceKelvin, planet.salinity, oxygenWeight, steam);
    const auto equilibrate = [&](double calcium) {
        return equilibrateOceanCarbon(ocean, mobile, 2.0 * calcium, calcium);
    };
    auto solution = equilibrate(carbon.dissolvedCalciumMol);
    if (dtYears > 0.0 && ocean.solutionKg > 0.0 && carbon.silicateCalciumMol > 0.0 && mobile > 0.0) {
        // Substep long geological intervals (<= 0.5 Myr) so carbonate equilibrium
        // tracks rapid Hadean/Archean weathering smoothly without 0.5^N overshoot.
        constexpr double MaxCarbonSubstepYears = 0.5e6;
        const int substeps = std::clamp(int(std::ceil(dtYears / MaxCarbonSubstepYears)), 1, 16);
        const double subDt = dtYears / double(substeps);
        for (int step = 0; step < substeps; ++step) {
            if (carbon.silicateCalciumMol <= 0.0 || mobile <= 0.0) break;
            const auto pressures = gasPressures({solution.atmosphereMol * PaPerBar / CarbonMolPerBar, oxygenWeight}, steam);
            const double cations = weatherableCationsMol(planet, pressures.carbonPa, solution.pH, subDt, workers);
            // Carbonic weathering converts two CO₂ into bicarbonate per Ca
            // (Kojima et al. 1997, Table 2, credits/planet.md). Already neutralized
            // bicarbonate and carbonate are products rather than fresh acid supply.
            const double acidCapacity = 0.5 * (solution.atmosphereMol + solution.aqueousCo2Mol);
            const double weathered = std::min({cations, carbon.silicateCalciumMol, acidCapacity});
            carbon.silicateCalciumMol -= weathered;
            carbon.dissolvedCalciumMol += weathered;
            if (weathered > 0.0) solution = equilibrate(carbon.dissolvedCalciumMol);
            const double extent = calciteExtent(ocean, solution, mobile, carbon.dissolvedCalciumMol, carbon.carbonateMol);
            if (extent != 0.0) {
                mobile -= extent;
                carbon.dissolvedCalciumMol -= extent;
                carbon.carbonateMol += extent;
                solution = equilibrate(carbon.dissolvedCalciumMol);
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
    planet.state.co2Bar = solution.atmosphereMol / CarbonMolPerBar;
    carbon.dissolvedMol = solution.dissolvedMol;
    carbon.oceanPH = solution.pH;
    carbon.calciteSaturation = solution.calciteSaturation;
    updateSurfaceBoilingPoint(planet);
}

} // namespace derivean::sim
