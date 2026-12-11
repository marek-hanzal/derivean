#pragma once

#include "SecularThermalTestSupport.hpp"
#include "SimulationTestSupport.hpp"
#include "crust-evolution/constant/CrustEvolutionConstants.hpp"
#include "crust-evolution/fn/AdvanceCrustEvolution.hpp"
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
#include <limits>
#include <vector>

namespace derivean::simulation::test {

// Unit verification of continuous dry mafic-root anatexis (#398): solver-consistent Moho temperature with strict NaN
// rejection, concave 1-20 GPa dry solidus, C^0 solidus & liquidus limits (including 300/1200/1800 K molten root under
// solid upper crust), 1.0 GPa decoupling, and exact generalized mixed-column Bernoulli delamination (1 vs 8 vs 1024).
inline void verifyCrustAnatexisUnitLaws(int& failureCount) {
    using namespace crustEvolution;
    using namespace secularThermal;

    constexpr double secondsPerYear = chronology::secondsPerJulianYear,
                     standardGravity = gravity::standardGravityMetersPerSecondSquared,
                     basaltDensity = oceanicBasaltDensityKilogramsPerCubicMeter,
                     felsicDensity = continentalFelsicDensityKilogramsPerCubicMeter, fortyFiveKilometers = 45'000.0;
    const auto grid = sphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(
        sphere::coarsePostImpactSubdivisionLevel, planetReferenceRadiusMeters);
    const double cellArea = grid->cellAreasSquareMeters[0U], inverseArea = grid->cellInverseAreasPerSquareMeter[0U],
                 baseUpperMass =
                     upperMantleMassFraction * (mantleTotalMassKilograms / grid->totalSurfaceAreaSquareMeters),
                 fortyFivePressure = fortyFiveKilometers * basaltDensity * standardGravity;
    const auto solidusAt = computeDryMaficRootAnatexisSolidusTemperatureKelvin;
    const auto mohoAt = computeCrustMohoTemperatureKelvin;
    const auto columnEnthalpy = computeMantleColumnEnthalpyJoulesPerSquareMeter;

    // 1. Analytic Moho temperature: subsolidus (300/900/1500 K), lumped steady internal heating, inverted/g=0, NaN.
    constexpr double radiogenicDensity = 0.8e-6;
    const double subsolidusMoho = mohoAt(300.0, 900.0, 1'500.0, fortyFiveKilometers, 0.0, standardGravity);
    const double bareConductance =
        computeMantleGeothermalHeatFluxWattsPerSquareMeter(1'500.0, 300.0, 0.0, standardGravity) / 1'200.0;
    const double halfResistance = 0.5 * (fortyFiveKilometers / oceanicBasaltThermalConductivityWattsPerMeterKelvin);
    const double subCrustResistance = std::max(
        0.0, (1.0 / bareConductance) - (fortyFiveKilometers / lithosphereThermalConductivityWattsPerMeterKelvin));
    const double steadyCrust = (300.0 / halfResistance + 1'500.0 / (halfResistance + subCrustResistance) +
                                radiogenicDensity * fortyFiveKilometers) /
                               (1.0 / halfResistance + 1.0 / (halfResistance + subCrustResistance));
    const double analyticSteadyMoho =
        2.0 * steadyCrust - 300.0 - radiogenicDensity * fortyFiveKilometers * halfResistance;
    const double invertedMoho = mohoAt(300.0, 1'600.0, 1'400.0, fortyFiveKilometers, 0.0, standardGravity);
    const double zeroGravityMoho = mohoAt(300.0, 900.0, 1'500.0, fortyFiveKilometers, 0.0, 0.0);
    const double notANumberSurfaceMoho =
        mohoAt(std::numeric_limits<double>::quiet_NaN(), 1'200.0, 1'800.0, fortyFiveKilometers, 0.0, standardGravity);
    const double moltenRootMoho = mohoAt(300.0, 1'200.0, 1'800.0, fortyFiveKilometers, 0.0, standardGravity);
    requireSimulationCondition(
        failureCount,
        subsolidusMoho > 1'200.0 && subsolidusMoho < 1'280.0 && subsolidusMoho < solidusAt(fortyFivePressure) &&
            std::abs(mohoAt(300.0, steadyCrust, 1'500.0, fortyFiveKilometers, 0.0, standardGravity) -
                     analyticSteadyMoho) < 1.0e-10 &&
            invertedMoho > 1'400.0 && invertedMoho < 1'600.0 &&
            std::abs(mohoAt(900.0, 900.0, 900.0, fortyFiveKilometers, 0.0, standardGravity) - 900.0) < 1.0e-12 &&
            zeroGravityMoho > 900.0 && zeroGravityMoho < 1'500.0 && std::isnan(notANumberSurfaceMoho) &&
            moltenRootMoho > computeDryMaficRootLiquidusTemperatureKelvin(fortyFivePressure),
        "Solver-consistent Moho temperature matches lumped steady conduction, stays 2nd-law bounded, propagates "
        "not-a-number, and identifies super-liquidus 300/1200/1800 K roots");

    // 2. Concave 1-20 GPa dry solidus, C^0 solidus & liquidus limits, 300/1200/1800 K zero restite, 1.0 GPa & g=0/NaN.
    struct AnatexisColumnSummary {
        double removedMaficMeters = 0.0, felsicAddedMeters = 0.0, continentalRadiogenic = 0.0, maximumDrift = 0.0;
    };

    const auto evaluateColumn = [&](double basaltMeters, double rootKelvin, double gravityValue) {
        const double basaltMass = basaltMeters * basaltDensity * cellArea;
        const double upperSpecific = columnEnthalpy(1'600.0, 1.0);
        double availableMantle = mantleTotalMassKilograms, continentalMass = 0.0, basaltRadiogenic = 3.0 * basaltMass,
               crustEnthalpy = columnEnthalpy(1'000.0, basaltMass * inverseArea) * cellArea,
               continentalRadiogenic = 0.0, upperMass = baseUpperMass * cellArea, upperRadiogenic = upperMass,
               upperEnthalpy = upperSpecific * upperMass, slabCooling = 0.0, felsicAdded = 0.0;
        const double initialMass = basaltMass + upperMass, initialEnthalpy = crustEnthalpy + upperEnthalpy,
                     initialRadiogenic = basaltRadiogenic + upperRadiogenic;
        const double removed = applyMaficRootAnatecticFelsicExtraction(
            basaltMass, basaltMass, cellArea, inverseArea, gravityValue, rootKelvin, 1.0e6 * secondsPerYear, true,
            upperSpecific, availableMantle, continentalMass, crustEnthalpy, basaltRadiogenic, continentalRadiogenic,
            upperMass, upperEnthalpy, upperRadiogenic, slabCooling, felsicAdded, 1.0);
        const double massDrift =
            std::abs(((basaltMass - removed) + continentalMass + upperMass) - initialMass) / initialMass;
        const double enthalpyDrift = std::abs((crustEnthalpy + upperEnthalpy) - initialEnthalpy) / initialEnthalpy;
        const double radiogenicDrift =
            std::abs((basaltRadiogenic + continentalRadiogenic + upperRadiogenic) - initialRadiogenic) /
            initialRadiogenic;
        return AnatexisColumnSummary{(removed * inverseArea) / basaltDensity,
                                     (felsicAdded * inverseArea) / felsicDensity, continentalRadiogenic,
                                     std::max({massDrift, enthalpyDrift, radiogenicDrift})};
    };
    const double solidusThree = solidusAt(3.0e9), solidusTwenty = solidusAt(20.0e9);
    const double endStepSolidus = solidusAt(
        fortyFivePressure - (evaluateColumn(fortyFiveKilometers, 1'000.0, standardGravity).removedMaficMeters *
                             basaltDensity * standardGravity));
    const double initialLiquidus = computeDryMaficRootLiquidusTemperatureKelvin(fortyFivePressure);
    const auto belowSolidus = evaluateColumn(fortyFiveKilometers, endStepSolidus - 0.01, standardGravity),
               aboveSolidus = evaluateColumn(fortyFiveKilometers, endStepSolidus + 0.01, standardGravity),
               peakSilicic = evaluateColumn(fortyFiveKilometers, endStepSolidus + 90.0, standardGravity),
               belowLiquidus = evaluateColumn(fortyFiveKilometers, initialLiquidus - 0.05, standardGravity),
               aboveLiquidus = evaluateColumn(fortyFiveKilometers, initialLiquidus + 0.01, standardGravity),
               moltenRootUnderSolidLid = evaluateColumn(fortyFiveKilometers, moltenRootMoho, standardGravity);
    const double oneGigapascalMeters = 1.0e9 / (basaltDensity * standardGravity);
    const auto lowPressureMelt = evaluateColumn(1.10 * oneGigapascalMeters, 1'475.0, standardGravity),
               highPressureDry = evaluateColumn(1.60 * oneGigapascalMeters, 1'475.0, standardGravity),
               notANumberGravity =
                   evaluateColumn(fortyFiveKilometers, 1'800.0, std::numeric_limits<double>::quiet_NaN());
    requireSimulationCondition(
        failureCount,
        std::abs(solidusAt(1.0e9) - 1'438.0) < 1.0e-9 && solidusThree > 1'570.0 && solidusThree < 1'595.0 &&
            solidusTwenty > 2'340.0 && solidusTwenty < 2'400.0 && belowSolidus.removedMaficMeters > 1'000.0 &&
            belowSolidus.felsicAddedMeters == 0.0 && belowSolidus.continentalRadiogenic == 0.0 &&
            aboveSolidus.felsicAddedMeters > 0.0 && aboveSolidus.felsicAddedMeters < 1.0e-2 &&
            peakSilicic.felsicAddedMeters > 5.0 && peakSilicic.maximumDrift < 1.0e-13 &&
            belowLiquidus.removedMaficMeters > 0.0 && belowLiquidus.removedMaficMeters < 1.0 &&
            aboveLiquidus.removedMaficMeters == 0.0 && aboveLiquidus.felsicAddedMeters == 0.0 &&
            moltenRootUnderSolidLid.removedMaficMeters == 0.0 && moltenRootUnderSolidLid.felsicAddedMeters == 0.0 &&
            evaluateColumn(0.9999 * oneGigapascalMeters, 1'550.0, standardGravity).removedMaficMeters == 0.0 &&
            evaluateColumn(1.0001 * oneGigapascalMeters, 1'550.0, standardGravity).felsicAddedMeters > 0.0 &&
            lowPressureMelt.felsicAddedMeters > 0.0 &&
            highPressureDry.removedMaficMeters > lowPressureMelt.removedMaficMeters &&
            highPressureDry.felsicAddedMeters == 0.0 &&
            evaluateColumn(fortyFiveKilometers, 1'550.0, 0.0).removedMaficMeters == 0.0 &&
            notANumberGravity.removedMaficMeters == 0.0 && std::isfinite(notANumberGravity.felsicAddedMeters),
        "Concave 1-20 GPa dry solidus is C^0 across solidus and liquidus, shuts off wholly molten local roots "
        "(300/1200/1800 K -> 0 restite/felsic), decouples 1.0 GPa, handles g=0/not-a-number, and conserves budgets");

    // 3. Generalized mixed-column Bernoulli delamination (2.0 GPa total, 1.0 GPa threshold, 0.1 GPa mafic layer, 5
    // Myr):
    //    exact across 1 vs 8 vs 1,024 slices for both subsolidus and supersolidus columns with retained felsic melt.
    const auto runMixedColumnSlices = [&](double rootKelvin, int sliceCount, double& felsicPressureOutput) {
        const double totalMass = (2.0e9 / standardGravity) * cellArea;
        double basaltMass = (0.1e9 / standardGravity) * cellArea, continentalMass = totalMass - basaltMass;
        double availableMantle = mantleTotalMassKilograms, crustEnthalpy = 0.0, basaltRadiogenic = 0.0,
               continentalRadiogenic = 0.0, upperMass = baseUpperMass * cellArea, upperEnthalpy = 0.0,
               upperRadiogenic = 0.0, slabCooling = 0.0;
        const double initialBasalt = basaltMass, initialContinental = continentalMass;
        const double sliceSeconds = (5.0e6 / static_cast<double>(sliceCount)) * secondsPerYear;
        for (int sliceIndex = 0; sliceIndex < sliceCount; ++sliceIndex) {
            double felsicAdded = 0.0;
            const double removed = applyMaficRootAnatecticFelsicExtraction(
                basaltMass, basaltMass + continentalMass, cellArea, inverseArea, standardGravity, rootKelvin,
                sliceSeconds, false, 0.0, availableMantle, continentalMass, crustEnthalpy, basaltRadiogenic,
                continentalRadiogenic, upperMass, upperEnthalpy, upperRadiogenic, slabCooling, felsicAdded, 1.0);
            basaltMass -= removed;
        }
        felsicPressureOutput = ((continentalMass - initialContinental) * inverseArea) * standardGravity;
        return ((initialBasalt - basaltMass) * inverseArea) * standardGravity;
    };
    double dryFelsicOne = 0.0, dryFelsicEight = 0.0, dryFelsicReference = 0.0;
    const double dryRemovedOne = runMixedColumnSlices(1'000.0, 1, dryFelsicOne),
                 dryRemovedEight = runMixedColumnSlices(1'000.0, 8, dryFelsicEight),
                 dryRemovedReference = runMixedColumnSlices(1'000.0, 1'024, dryFelsicReference);
    double hotFelsicOne = 0.0, hotFelsicEight = 0.0, hotFelsicReference = 0.0;
    const double hotRemovedOne = runMixedColumnSlices(1'600.0, 1, hotFelsicOne),
                 hotRemovedEight = runMixedColumnSlices(1'600.0, 8, hotFelsicEight),
                 hotRemovedReference = runMixedColumnSlices(1'600.0, 1'024, hotFelsicReference);
    requireSimulationCondition(
        failureCount,
        std::abs(dryRemovedOne - 0.0787365e9) < 1.0e5 &&
            std::abs(dryRemovedOne - dryRemovedEight) < 1.0e-12 * dryRemovedOne &&
            std::abs(dryRemovedOne - dryRemovedReference) < 1.0e-11 * dryRemovedOne && dryFelsicOne == 0.0 &&
            hotRemovedOne > 0.0 && hotFelsicOne > 0.0 &&
            std::abs(hotRemovedOne - hotRemovedReference) < 2.0e-3 * hotRemovedReference &&
            std::abs(hotRemovedEight - hotRemovedReference) < 2.0e-4 * hotRemovedReference &&
            std::abs(hotFelsicOne - hotFelsicReference) < 2.0e-3 * hotFelsicReference &&
            std::abs(hotFelsicEight - hotFelsicReference) < 2.0e-4 * hotFelsicReference,
        "Mixed-column Bernoulli delamination (2.0/1.0/0.1 GPa, 5 Myr) is semigroup-exact subsolidus (<1e-11) and "
        "2nd-order accurate supersolidus (<0.2% across 1 vs 8 vs 1,024 slices)");

    // 4. Coupled 5 Myr anatexis step-halving convergence (1 vs 2 vs 8 slices) on uniform 45 km basalt planet.
    const std::size_t cellCount = grid->totalCellCount;
    const double mantleColumnMass = mantleTotalMassKilograms / grid->totalSurfaceAreaSquareMeters,
                 lowerColumnMass = lowerMantleMassFraction * mantleColumnMass,
                 thickMass = fortyFiveKilometers * basaltDensity, remainingUpperMass = baseUpperMass - thickMass;
    const auto runCoupledHalving = [&](int sliceCount, double& restiteMetersOutput) {
        auto crust = initializeCrustPlanetState(*grid, mantleTotalMassKilograms);
        for (auto& cell : crust.cells) {
            cell.oceanicBasaltMassPerSquareMeter = thickMass;
            cell.crustColumnEnthalpyJoulesPerSquareMeter = columnEnthalpy(1'250.0, thickMass);
            cell.oceanicBasaltRadiogenicMassPerSquareMeter = 3.0 * thickMass;
            cell.plateThermalAgeSeconds = 10.0e6 * secondsPerYear;
            cell.lithosphereAgeSeconds = 100.0e6 * secondsPerYear;
            refreshDerivedCrustCellProperties(cell);
            refreshCrustTemperatureAndRadiogenicFlux(cell, 0.0);
        }
        summarizeCrustPlanetState(*grid, 0.0, crust);
        crust.massLedger.currentMantleMassKilograms -= crust.massLedger.totalOceanicBasaltMassKilograms;
        std::vector<SecularThermalCellState> thermal(cellCount, {.mantlePotentialTemperatureKelvin = 1'600.0,
                                                                 .surfaceTemperatureKelvin = 300.0,
                                                                 .thermalLithosphereThicknessMeters = 20'000.0});
        std::vector<double> upperMasses(cellCount, remainingUpperMass),
            upperEnthalpies(cellCount, columnEnthalpy(1'600.0, remainingUpperMass)),
            upperRadiogenic(cellCount, baseUpperMass - 3.0 * thickMass), lowerRadiogenic(cellCount, lowerColumnMass);
        MantleCrustThermalCoupling coupling{lowerColumnMass, 0.0, upperMasses, upperEnthalpies, upperRadiogenic,
                                            lowerRadiogenic};
        const auto plates = tectonicPlates::initializeTectonicPlatePlanetState(*grid);
        const double sliceSeconds = (5.0e6 / static_cast<double>(sliceCount)) * secondsPerYear;
        for (int sliceIndex = 0; sliceIndex < sliceCount; ++sliceIndex) {
            if (!advanceCrustEvolutionPlanetState(*grid, thermal, plates, 1'600.0, standardGravity, true, sliceSeconds,
                                                  sliceSeconds * (sliceIndex + 1), crust, &coupling)) {
                return -1.0;
            }
        }
        restiteMetersOutput = crust.massLedger.cumulativeBasaltToMantleRecycledMassKilograms /
                              (grid->totalSurfaceAreaSquareMeters * basaltDensity);
        return crust.cells[0U].continentalFelsicMassPerSquareMeter / felsicDensity;
    };
    double restiteOne = 0.0, restiteTwo = 0.0, restiteEight = 0.0;
    const double felsicOne = runCoupledHalving(1, restiteOne), felsicTwo = runCoupledHalving(2, restiteTwo),
                 felsicEight = runCoupledHalving(8, restiteEight);
    const double felsicErrorOne = std::abs(felsicOne - felsicEight), felsicErrorTwo = std::abs(felsicTwo - felsicEight);
    requireSimulationCondition(
        failureCount,
        felsicOne > 0.0 && felsicErrorOne < 2.0e-3 * felsicEight && felsicErrorTwo < 0.5 * felsicErrorOne &&
            felsicErrorTwo < 1.0e-3 * felsicEight && std::abs(restiteTwo - restiteEight) < 5.0e-3 * restiteEight,
        "Coupled 5 Myr anatexis step-halving converges cleanly across 1/2/8 slices (<0.2% felsic, <0.5% restite)");
}

} // namespace derivean::simulation::test
