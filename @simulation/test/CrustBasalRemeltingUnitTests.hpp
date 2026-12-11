#pragma once

#include "CrustAnatexisUnitTests.hpp"
#include "SimulationTestSupport.hpp"
#include "crust-evolution/constant/CrustEvolutionConstants.hpp"
#include "crust-evolution/fn/AdvanceCrustEvolution.hpp"
#include "crust-evolution/fn/ApplyBasalCrustThermalRemelting.hpp"
#include "crust-evolution/fn/ApplyCrustRootDelamination.hpp"
#include "crust-evolution/fn/EvaluateCrustBoundaries.hpp"
#include "crust-evolution/fn/EvaluateCrustRootAnatexis.hpp"
#include "crust-evolution/fn/EvaluateCrustThermalProperties.hpp"
#include "gravity/constant/StandardGravity.hpp"
#include "planet-chronology/constant/PlanetGenerationTime.hpp"
#include "secular-thermal/constant/SecularThermalConstants.hpp"
#include "secular-thermal/fn/EvaluateMantleEnthalpy.hpp"
#include "sphere/constant/PlanetaryGridResolution.hpp"
#include "sphere/fn/BuildVoronoiSphereGrid.hpp"
#include "tectonic-plates/fn/AdvanceTectonicPlates.hpp"

#include <cmath>
#include <cstddef>
#include <vector>

namespace derivean::simulation::test {

// Moho-interface Stefan basal remelting invariants (isothermal/inverted zero, C^0 at liquidus/T_c/T_s, T_c
// monotonicity, layered felsic+basalt, step-halving convergence), Yasuda (1994) high-pressure liquidus narrowing,
// near-liquidus 3.4 GPa wipeout prevention, and simultaneous mafic + deep felsic delamination convergence (#398).
inline void verifyCrustBasalRemeltingAndCoupledDelaminationLaws(int& failureCount) {
    using namespace crustEvolution;
    using namespace secularThermal;

    constexpr double secondsPerYear = chronology::secondsPerJulianYear, millionYearSeconds = 1.0e6 * secondsPerYear,
                     standardGravity = gravity::standardGravityMetersPerSecondSquared,
                     basaltDensity = oceanicBasaltDensityKilogramsPerCubicMeter,
                     felsicDensity = continentalFelsicDensityKilogramsPerCubicMeter;
    const auto grid = sphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(
        sphere::coarsePostImpactSubdivisionLevel, planetReferenceRadiusMeters);
    const double cellArea = grid->cellAreasSquareMeters[0U], inverseArea = grid->cellInverseAreasPerSquareMeter[0U],
                 baseUpperMass =
                     upperMantleMassFraction * (mantleTotalMassKilograms / grid->totalSurfaceAreaSquareMeters);
    const auto columnEnthalpy = computeMantleColumnEnthalpyJoulesPerSquareMeter;

    // 1. Moho-interface Stefan basal remelting: isothermal/inverted zero, C^0 at T_liq/T_c/T_s, T_c monotonicity,
    //    layered 1 km basalt + 44 km felsic, and 1 vs 8 vs 64 step-halving convergence at +0.01 / +0.1 / +112 K.
    const auto runBasalRemelt = [&](double basaltMeters, double felsicMeters, double surfaceKelvin, double crustKelvin,
                                    double mantleKelvin, double durationMillionYears, int sliceCount, bool coupled,
                                    double& maximumDriftOutput, double gravityValue = standardGravity) {
        const SecularThermalCellState thermal{.mantlePotentialTemperatureKelvin = mantleKelvin,
                                              .surfaceTemperatureKelvin = surfaceKelvin,
                                              .mantleMeltFraction = computeMantleMeltFraction(mantleKelvin)};
        const double startBasalt = basaltMeters * basaltDensity * cellArea,
                     felsicMass = felsicMeters * felsicDensity * cellArea, startTotal = startBasalt + felsicMass;
        double basalt = startBasalt, ageMass = startTotal * 100.0 * millionYearSeconds,
               crustEnthalpy = columnEnthalpy(crustKelvin, startTotal * inverseArea) * cellArea,
               basaltRadiogenic = 3.0 * startBasalt, upperMass = baseUpperMass * cellArea,
               upperEnthalpy = columnEnthalpy(mantleKelvin, baseUpperMass) * cellArea, upperRadiogenic = upperMass,
               availableMantle = mantleTotalMassKilograms, slabCooling = 0.0;
        const double initialMass = startTotal + upperMass, initialEnthalpy = crustEnthalpy + upperEnthalpy,
                     initialRadiogenic = basaltRadiogenic + upperRadiogenic,
                     sliceSeconds = (durationMillionYears * millionYearSeconds) / static_cast<double>(sliceCount);
        CrustSubcycleRates rates{};
        for (int sliceIndex = 0; sliceIndex < sliceCount; ++sliceIndex) {
            if (!applyBasalSuperLiquidusCrustRemelting(
                    thermal, crustKelvin, gravityValue, cellArea, inverseArea, sliceSeconds, 200.0 * millionYearSeconds,
                    coupled, availableMantle, basalt, felsicMass, 0.0, ageMass, crustEnthalpy, basaltRadiogenic,
                    upperMass, upperEnthalpy, upperRadiogenic, slabCooling, rates)) {
                return -1.0;
            }
        }
        maximumDriftOutput =
            coupled ? std::max({std::abs(((basalt + felsicMass) + upperMass) - initialMass) / initialMass,
                                std::abs((crustEnthalpy + upperEnthalpy) - initialEnthalpy) / initialEnthalpy,
                                std::abs((basaltRadiogenic + upperRadiogenic) - initialRadiogenic) / initialRadiogenic})
                    : 0.0;
        return ((startBasalt - basalt) * inverseArea) / basaltDensity;
    };
    double drift = 0.0;
    const double isothermalRemoved = runBasalRemelt(1'000.0, 0.0, 1'700.0, 1'700.0, 1'700.0, 1.0, 1, true, drift);
    const double nearIsothermalRemoved =
        runBasalRemelt(1'000.0, 0.0, 1'700.0, 1'700.0 - 1.0e-6, 1'700.0, 1.0, 1, false, drift);
    const double invertedRemoved = runBasalRemelt(45'000.0, 0.0, 300.0, 1'750.0, 1'600.0, 1.0, 1, true, drift);
    const double fortyFivePressure = 45'000.0 * basaltDensity * standardGravity;
    const double liquidusFortyFive = computeDryMaficRootLiquidusTemperatureKelvin(fortyFivePressure);
    const double tinySingle =
                     runBasalRemelt(45'000.0, 0.0, 300.0, 1'200.0, liquidusFortyFive + 0.01, 1.0, 1, false, drift),
                 tinyEight =
                     runBasalRemelt(45'000.0, 0.0, 300.0, 1'200.0, liquidusFortyFive + 0.01, 1.0, 8, false, drift),
                 tinyReference =
                     runBasalRemelt(45'000.0, 0.0, 300.0, 1'200.0, liquidusFortyFive + 0.01, 1.0, 64, false, drift);
    const double smallSingle =
                     runBasalRemelt(45'000.0, 0.0, 300.0, 1'200.0, liquidusFortyFive + 0.1, 1.0, 1, false, drift),
                 smallReference =
                     runBasalRemelt(45'000.0, 0.0, 300.0, 1'200.0, liquidusFortyFive + 0.1, 1.0, 64, false, drift);
    double coupledDrift = 0.0;
    const double strongSingle = runBasalRemelt(45'000.0, 0.0, 300.0, 1'200.0, 1'800.0, 1.0, 1, true, coupledDrift),
                 strongEight = runBasalRemelt(45'000.0, 0.0, 300.0, 1'200.0, 1'800.0, 1.0, 8, true, drift),
                 strongReference = runBasalRemelt(45'000.0, 0.0, 300.0, 1'200.0, 1'800.0, 1.0, 64, true, drift);
    const double zeroGravityRemoved = runBasalRemelt(45'000.0, 0.0, 300.0, 1'200.0, 1'800.0, 1.0, 1, false, drift, 0.0);
    const double coolCrustMelt = runBasalRemelt(10'000.0, 0.0, 300.0, 1'500.0, 1'950.0, 1.0, 1, false, drift),
                 warmCrustMelt = runBasalRemelt(10'000.0, 0.0, 300.0, 1'580.0, 1'950.0, 1.0, 1, false, drift),
                 hotCrustMelt = runBasalRemelt(10'000.0, 0.0, 300.0, 1'650.0, 1'950.0, 1.0, 1, false, drift);
    const double acrossCrustBelow = runBasalRemelt(45'000.0, 0.0, 300.0, liquidusFortyFive - 1.0e-6,
                                                   liquidusFortyFive + 0.20, 1.0, 1, false, drift),
                 acrossCrustAbove = runBasalRemelt(45'000.0, 0.0, 300.0, liquidusFortyFive + 1.0e-6,
                                                   liquidusFortyFive + 0.20, 1.0, 1, false, drift);
    const double liquidusOneHundred =
        computeDryMaficRootLiquidusTemperatureKelvin(100.0 * basaltDensity * standardGravity);
    const double acrossSurfaceBelow = runBasalRemelt(100.0, 0.0, liquidusOneHundred - 1.0e-6, liquidusOneHundred + 0.20,
                                                     liquidusOneHundred + 0.40, 1.0, 1, false, drift),
                 acrossSurfaceAbove = runBasalRemelt(100.0, 0.0, liquidusOneHundred + 1.0e-6, liquidusOneHundred + 0.20,
                                                     liquidusOneHundred + 0.40, 1.0, 1, false, drift);
    const double layeredSingle = runBasalRemelt(1'000.0, 44'000.0, 300.0, 1'200.0, 2'000.0, 1.0, 1, false, drift),
                 layeredReference = runBasalRemelt(1'000.0, 44'000.0, 300.0, 1'200.0, 2'000.0, 1.0, 64, false, drift);
    requireSimulationCondition(
        failureCount,
        isothermalRemoved == 0.0 && nearIsothermalRemoved >= 0.0 && nearIsothermalRemoved < 1.0e-3 &&
            invertedRemoved == 0.0 && tinySingle > 0.0 && tinySingle < 0.5 &&
            std::abs(tinySingle - tinyReference) < 1.0e-2 * tinyReference &&
            std::abs(tinyEight - tinyReference) < 1.0e-3 * tinyReference && smallSingle > 8.0 * tinySingle &&
            smallSingle < 5.0 && std::abs(smallSingle - smallReference) < 1.0e-2 * smallReference &&
            strongSingle > 1'000.0 && coupledDrift < 1.0e-13 && zeroGravityRemoved >= 0.0 &&
            zeroGravityRemoved < 0.05 * strongSingle &&
            std::abs(strongSingle - strongReference) < 1.0e-2 * strongReference &&
            std::abs(strongEight - strongReference) < 1.0e-3 * strongReference && hotCrustMelt > warmCrustMelt &&
            warmCrustMelt > coolCrustMelt &&
            std::abs(acrossCrustAbove - acrossCrustBelow) < 1.0e-4 * std::max(1.0e-6, acrossCrustBelow) &&
            std::abs(acrossSurfaceAbove - acrossSurfaceBelow) < 1.0e-4 * std::max(1.0e-6, acrossSurfaceBelow) &&
            layeredSingle > 0.0 && std::abs(layeredSingle - layeredReference) < 1.0e-2 * layeredReference,
        "Moho-interface Stefan basal remelting vanishes continuously at isothermal/inverted/liquidus/T_c/T_s limits, "
        "drops to pure conduction at g=0, rises with T_c, handles layered crust, and converges cleanly under halving");

    // 2. Yasuda et al. (1994) high-pressure dry melting interval narrowing & monotone liquidus across 1-25 GPa.
    const double intervalOne = computeDryMaficRootMeltingIntervalKelvin(1.0e9),
                 intervalFive = computeDryMaficRootMeltingIntervalKelvin(5.0e9),
                 intervalTwenty = computeDryMaficRootMeltingIntervalKelvin(20.0e9);
    const double liquidusOne = computeDryMaficRootLiquidusTemperatureKelvin(1.0e9),
                 liquidusThree = computeDryMaficRootLiquidusTemperatureKelvin(3.0e9),
                 liquidusFive = computeDryMaficRootLiquidusTemperatureKelvin(5.0e9),
                 liquidusTwenty = computeDryMaficRootLiquidusTemperatureKelvin(20.0e9),
                 liquidusTwentyFive = computeDryMaficRootLiquidusTemperatureKelvin(25.0e9);
    requireSimulationCondition(
        failureCount,
        std::abs(intervalOne - 225.0) < 1.0e-9 && intervalFive < 140.0 && intervalTwenty < 100.0 &&
            intervalTwenty > 95.0 && liquidusOne < liquidusThree && liquidusThree < liquidusFive &&
            liquidusFive < liquidusTwenty && liquidusTwenty < liquidusTwentyFive &&
            std::abs(liquidusTwenty - 2'469.0) < 10.0,
        "Dry basalt melting interval narrows smoothly with pressure (225 K @ 1 GPa -> <140 K @ 5 GPa -> <100 K @ 20 "
        "GPa) with strictly monotone liquidus matching Yasuda et al. (1994)");

    // 3. Near-liquidus 3.4 GPa wipeout prevention (1 K below liquidus, 5 Myr) & simultaneous 1.9 GPa felsic + 0.1 GPa
    //    mafic coupled Strang-split delamination convergence (1 vs 2 vs 64 slices).
    const double deepPressure = 3.4e9;
    const double deepBasaltMeters = deepPressure / (basaltDensity * standardGravity);
    const double oneKelvinBelowLiquidus = computeDryMaficRootLiquidusTemperatureKelvin(deepPressure) - 1.0;
    const auto runNearLiquidusDelamination = [&](int sliceCount) {
        double basalt = deepBasaltMeters * basaltDensity * cellArea, continental = 0.0,
               availableMantle = mantleTotalMassKilograms, crustEnthalpy = 0.0, basaltRadiogenic = 0.0,
               continentalRadiogenic = 0.0, upperMass = baseUpperMass * cellArea, upperEnthalpy = 0.0,
               upperRadiogenic = 0.0, slabCooling = 0.0;
        const double startBasalt = basalt, sliceSeconds = (5.0 * millionYearSeconds) / static_cast<double>(sliceCount);
        for (int sliceIndex = 0; sliceIndex < sliceCount; ++sliceIndex) {
            double felsicAdded = 0.0;
            const double removed = applyMaficRootAnatecticFelsicExtraction(
                basalt, basalt + continental, cellArea, inverseArea, standardGravity, oneKelvinBelowLiquidus,
                sliceSeconds, false, 0.0, availableMantle, continental, crustEnthalpy, basaltRadiogenic,
                continentalRadiogenic, upperMass, upperEnthalpy, upperRadiogenic, slabCooling, felsicAdded, 1.0);
            basalt -= removed;
        }
        return ((startBasalt - basalt) * inverseArea) / basaltDensity;
    };
    const double nearLiquidusOne = runNearLiquidusDelamination(1), nearLiquidusTwo = runNearLiquidusDelamination(2),
                 nearLiquidusReference = runNearLiquidusDelamination(64);
    const auto runSimultaneousDelamination = [&](int sliceCount) {
        const SecularThermalCellState thermal{.mantlePotentialTemperatureKelvin = 1'200.0,
                                              .surfaceTemperatureKelvin = 300.0};
        double basalt = (0.1e9 / standardGravity) * cellArea, continental = (1.9e9 / standardGravity) * cellArea,
               ageMass = (basalt + continental) * 100.0 * millionYearSeconds, crustEnthalpy = 0.0,
               basaltRadiogenic = 0.0, continentalRadiogenic = 0.0, upperMass = baseUpperMass * cellArea,
               upperEnthalpy = 0.0, upperRadiogenic = 0.0, availableMantle = mantleTotalMassKilograms,
               slabCooling = 0.0, preDelaminationKelvin = 0.0;
        const double startBasalt = basalt, sliceSeconds = (5.0 * millionYearSeconds) / static_cast<double>(sliceCount);
        CrustSubcycleRates rates{};
        for (int sliceIndex = 0; sliceIndex < sliceCount; ++sliceIndex) {
            if (!applyLocalCrustRootDelaminationAndAnatexis(
                    thermal, 900.0, standardGravity, cellArea, inverseArea, sliceSeconds, 200.0 * millionYearSeconds,
                    false, 0.0, availableMantle, basalt, continental, 0.0, ageMass, crustEnthalpy, basaltRadiogenic,
                    continentalRadiogenic, upperMass, upperEnthalpy, upperRadiogenic, slabCooling,
                    preDelaminationKelvin, rates)) {
                return -1.0;
            }
        }
        return ((startBasalt - basalt) * inverseArea) * standardGravity;
    };
    const double simultaneousOne = runSimultaneousDelamination(1),
                 simultaneousReference = runSimultaneousDelamination(64);
    requireSimulationCondition(
        failureCount,
        nearLiquidusOne > 500.0 && nearLiquidusTwo > 500.0 &&
            std::abs(nearLiquidusOne - nearLiquidusReference) < 1.0e-2 * nearLiquidusReference &&
            std::abs(nearLiquidusTwo - nearLiquidusReference) < 5.0e-3 * nearLiquidusReference &&
            simultaneousOne > 0.07e9 &&
            std::abs(simultaneousOne - simultaneousReference) < 5.0e-3 * simultaneousReference,
        "Near-liquidus 3.4 GPa delamination avoids midpoint wipeout (<1% across 1/2/64 slices) and simultaneous "
        "mafic + deep felsic delamination converges to <0.5%");

    // 4. Negative coupled upper-mantle enthalpy (-1 J/m^2) rejects atomically with complete bit-identical state (#57).
    auto faultCrust = initializeCrustPlanetState(*grid, mantleTotalMassKilograms);
    const std::size_t cellCount = grid->totalCellCount;
    const double thirtyKilometerMass = 30'000.0 * basaltDensity;
    for (auto& cell : faultCrust.cells) {
        cell.oceanicBasaltMassPerSquareMeter = thirtyKilometerMass;
        cell.crustColumnEnthalpyJoulesPerSquareMeter = columnEnthalpy(1'200.0, thirtyKilometerMass);
        cell.oceanicBasaltRadiogenicMassPerSquareMeter = 3.0 * thirtyKilometerMass;
        refreshDerivedCrustCellProperties(cell);
        refreshCrustTemperatureAndRadiogenicFlux(cell, 0.0);
    }
    summarizeCrustPlanetState(*grid, 0.0, faultCrust);
    const auto faultSnapshot = faultCrust;
    std::vector<SecularThermalCellState> faultThermal(cellCount, {.mantlePotentialTemperatureKelvin = 1'800.0,
                                                                  .surfaceTemperatureKelvin = 300.0,
                                                                  .thermalLithosphereThicknessMeters = 20'000.0});
    std::vector<double> faultUpperMasses(cellCount, baseUpperMass),
        faultUpperEnthalpies(cellCount, columnEnthalpy(1'800.0, baseUpperMass)),
        faultUpperRadiogenic(cellCount, baseUpperMass), faultLowerRadiogenic(cellCount, baseUpperMass);
    faultUpperEnthalpies[0U] = -1.0;
    const auto expectedMasses = faultUpperMasses, expectedEnthalpies = faultUpperEnthalpies,
               expectedRadiogenic = faultUpperRadiogenic;
    MantleCrustThermalCoupling faultCoupling{
        baseUpperMass, 0.0, faultUpperMasses, faultUpperEnthalpies, faultUpperRadiogenic, faultLowerRadiogenic};
    const auto stagnantPlates = tectonicPlates::initializeTectonicPlatePlanetState(*grid);
    const bool rejectedNegativeEnthalpy =
        !advanceCrustEvolutionPlanetState(*grid, faultThermal, stagnantPlates, 1'800.0, standardGravity, true,
                                          millionYearSeconds, millionYearSeconds, faultCrust, &faultCoupling);
    const bool completeFaultRollback =
        rejectedNegativeEnthalpy && faultUpperMasses == expectedMasses && faultUpperEnthalpies == expectedEnthalpies &&
        faultUpperRadiogenic == expectedRadiogenic && areCrustPlanetStatesBitIdentical(faultCrust, faultSnapshot);
    requireSimulationCondition(
        failureCount, completeFaultRollback,
        "Negative coupled upper-mantle enthalpy (-1 J/m^2) is rejected atomically before basal recycling with "
        "complete bit-identical state");
}

} // namespace derivean::simulation::test
