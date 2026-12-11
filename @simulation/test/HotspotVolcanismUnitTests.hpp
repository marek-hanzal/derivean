#pragma once

#include "SimulationTestSupport.hpp"
#include "crust-evolution/constant/CrustEvolutionConstants.hpp"
#include "crust-evolution/fn/AdvanceCrustEvolution.hpp"
#include "crust-evolution/fn/ApplyCrustLocalProcesses.hpp"
#include "crust-evolution/fn/ApplyHotspotPlumeVolcanism.hpp"
#include "crust-evolution/fn/EvaluateCrustBuoyancyAndMelting.hpp"
#include "crust-evolution/fn/EvaluateCrustThermalProperties.hpp"
#include "crust-evolution/fn/PrepareCrustSubcycleWorkspace.hpp"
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

// Unit verification of local intraplate decompression volcanism (#397): C^0 Hirschmann + derived adiabat onset,
// remote invariance, 100 Myr trace-film continuity, young/old parity, small-transfer enthalpy, and RK2 + Rayleigh HPE.
inline void verifyHotspotDecompressionVolcanismUnitLaws(int& failureCount) {
    using namespace crustEvolution;
    using namespace secularThermal;

    constexpr double secondsPerYear = chronology::secondsPerJulianYear, millionYearSeconds = 1.0e6 * secondsPerYear,
                     standardGravity = gravity::standardGravityMetersPerSecondSquared,
                     basaltDensity = oceanicBasaltDensityKilogramsPerCubicMeter,
                     lithosphereDensity = tectonicPlates::lithosphereReferenceDensityKilogramsPerCubicMeter;
    const auto grid = sphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(
        sphere::coarsePostImpactSubdivisionLevel, planetReferenceRadiusMeters);
    const std::size_t cellCount = grid->totalCellCount;
    const double cellArea = grid->cellAreasSquareMeters[0U], inverseArea = grid->cellInverseAreasPerSquareMeter[0U],
                 baseUpperMass =
                     upperMantleMassFraction * (mantleTotalMassKilograms / grid->totalSurfaceAreaSquareMeters),
                 eightKilometerMass = 8'000.0 * basaltDensity;
    const auto onsetAt = computeLidBaseDecompressionMeltOnsetPotentialTemperatureKelvin;
    const auto columnEnthalpy = computeMantleColumnEnthalpyJoulesPerSquareMeter;

    struct ColumnHotspotSummary {
        double addedBasaltMeters = 0.0, addedBasaltMass = 0.0, addedRadiogenic = 0.0, remainingUpperMass = 0.0,
               remainingUpperEnthalpy = 0.0, maximumRelativeDrift = 0.0;
    };

    struct HotspotCase {
        double donorKelvin = 1'780.0, surfaceKelvin = 300.0, crustKelvin = 700.0, basaltMass = 0.0,
               plateAgeMillionYears = 100.0, upwellingMetersPerYear = 0.08, donorMass = 0.0, durationYears = 1.0e6;
        int substeps = 1;
        bool coupled = true;
    };

    const auto evaluateColumn = [&](HotspotCase parameters) {
        parameters.basaltMass = parameters.basaltMass == 0.0 ? eightKilometerMass : parameters.basaltMass;
        parameters.donorMass = parameters.donorMass == 0.0 ? baseUpperMass : parameters.donorMass;
        const SecularThermalCellState thermalCell{.mantlePotentialTemperatureKelvin = parameters.donorKelvin,
                                                  .surfaceTemperatureKelvin = parameters.surfaceKelvin,
                                                  .mantleUpwellingVelocityMetersPerSecond =
                                                      parameters.upwellingMetersPerYear / secondsPerYear};
        double availableMantle = mantleTotalMassKilograms, basalt = parameters.basaltMass * cellArea,
               crustEnthalpy = columnEnthalpy(parameters.crustKelvin, parameters.basaltMass) * cellArea,
               basaltRadiogenic = basalt, upperMass = parameters.donorMass * cellArea,
               upperEnthalpy = columnEnthalpy(parameters.donorKelvin, parameters.donorMass) * cellArea,
               upperRadiogenic = upperMass, totalAdded = 0.0;
        const double initialMass = basalt + upperMass, initialEnthalpy = crustEnthalpy + upperEnthalpy,
                     initialBasaltRadiogenic = basaltRadiogenic, initialRadiogenic = basaltRadiogenic + upperRadiogenic,
                     stepSeconds =
                         (parameters.durationYears / static_cast<double>(parameters.substeps)) * secondsPerYear;
        for (int stepIndex = 0; stepIndex < parameters.substeps; ++stepIndex) {
            double remainingBudget = 0.25 * upperRadiogenic;
            totalAdded += applyHotspotPlumeVolcanism(
                thermalCell, parameters.crustKelvin, parameters.plateAgeMillionYears * millionYearSeconds,
                standardGravity, cellArea, inverseArea, stepSeconds, parameters.coupled, remainingBudget,
                availableMantle, basalt, 0.0, 0.0, crustEnthalpy, basaltRadiogenic, upperMass, upperEnthalpy,
                upperRadiogenic);
        }
        const double drift =
            parameters.coupled
                ? std::max({std::abs((basalt + upperMass) - initialMass) / initialMass,
                            std::abs((crustEnthalpy + upperEnthalpy) - initialEnthalpy) / initialEnthalpy,
                            std::abs((basaltRadiogenic + upperRadiogenic) - initialRadiogenic) / initialRadiogenic})
                : 0.0;
        return ColumnHotspotSummary{(totalAdded * inverseArea) / basaltDensity,
                                    totalAdded * inverseArea,
                                    (basaltRadiogenic - initialBasaltRadiogenic) * inverseArea,
                                    upperMass * inverseArea,
                                    upperEnthalpy * inverseArea,
                                    drift};
    };

    // 1. C^0 onset (Hirschmann + derived adiabat), C^1 past 10 GPa, compacted 60 km threshold, and conservation.
    const double sixtyKilometerMass = 60'000.0 * basaltDensity,
                 plateMeters = computeOceanicThermalLithosphereThicknessMeters(100.0 * millionYearSeconds),
                 lidOnset =
                     onsetAt((eightKilometerMass + lithosphereDensity * (plateMeters - 8'000.0)) * standardGravity),
                 onsetTen = onsetAt(10.0e9), leftSlope = (onsetTen - onsetAt(9.999e9)) / 1.0e6,
                 rightSlope = (onsetAt(10.001e9) - onsetTen) / 1.0e6;
    const auto aboveOnset = evaluateColumn({.donorKelvin = lidOnset + 0.01}),
               strongOnset = evaluateColumn({.donorKelvin = lidOnset + 50.0});
    requireSimulationCondition(
        failureCount,
        evaluateColumn({.donorKelvin = lidOnset - 0.01}).addedBasaltMeters == 0.0 &&
            evaluateColumn({.donorKelvin = lidOnset}).addedBasaltMeters <= 1.0e-11 &&
            aboveOnset.addedBasaltMeters > 0.0 && aboveOnset.addedBasaltMeters < 0.02 &&
            strongOnset.addedBasaltMeters > 20.0 && strongOnset.maximumRelativeDrift < 1.0e-13 &&
            evaluateColumn({.donorKelvin = 1'700.0, .basaltMass = sixtyKilometerMass}).addedBasaltMeters == 0.0 &&
            evaluateColumn({.donorKelvin = 1'715.0, .basaltMass = sixtyKilometerMass}).addedBasaltMeters > 0.0 &&
            onsetAt(14.0e9) > onsetTen && std::abs(rightSlope - leftSlope) < 1.0e-2 * rightSlope,
        "Lid-base onset is C^0 across T_onset(P_lid), C^1 past 10 GPa, honors compacted 60 km stratigraphy, and "
        "conserves mass/enthalpy/HPE (<1e-13)");

    // 2. Remote invariance, old/young coupled/uncoupled parity, 100 Myr trace-film continuity, and remelt age reset.
    const auto runRemoteState = [&](double remoteKelvin, double globalMeanKelvin) {
        std::vector<SecularThermalCellState> thermal(cellCount, {.mantlePotentialTemperatureKelvin = remoteKelvin,
                                                                 .surfaceTemperatureKelvin = 300.0,
                                                                 .thermalLithosphereThicknessMeters = 60'000.0});
        thermal[0U].mantlePotentialTemperatureKelvin = 1'780.0;
        thermal[0U].mantleUpwellingVelocityMetersPerSecond = 0.08 / secondsPerYear;
        const auto plates = tectonicPlates::initializeTectonicPlatePlanetState(*grid);
        auto crust = initializeCrustPlanetState(*grid, mantleTotalMassKilograms);
        crust.cells[0U].oceanicBasaltMassPerSquareMeter = eightKilometerMass;
        crust.cells[0U].plateThermalAgeSeconds = crust.cells[0U].lithosphereAgeSeconds = 100.0 * millionYearSeconds;
        refreshDerivedCrustCellProperties(crust.cells[0U]);
        crust.massLedger.currentMantleMassKilograms -= eightKilometerMass * cellArea;
        crust.massLedger.totalOceanicBasaltMassKilograms = eightKilometerMass * cellArea;
        return advanceCrustEvolutionPlanetState(*grid, thermal, plates, globalMeanKelvin, standardGravity, true,
                                                millionYearSeconds, 101.0 * millionYearSeconds, crust)
                   ? crust.cells[0U].oceanicBasaltMassPerSquareMeter
                   : -1.0;
    };
    const auto runFinalized = [&](double startBasaltMass, double crustKelvin, double donorKelvin, double surfaceKelvin,
                                  double plateAgeMillionYears, double durationMillionYears,
                                  double& finalPlateAgeOutput) {
        auto crust = initializeCrustPlanetState(*grid, mantleTotalMassKilograms);
        auto& cell = crust.cells[0U];
        cell.oceanicBasaltMassPerSquareMeter = cell.oceanicBasaltRadiogenicMassPerSquareMeter = startBasaltMass;
        cell.crustColumnEnthalpyJoulesPerSquareMeter = columnEnthalpy(crustKelvin, startBasaltMass);
        cell.plateThermalAgeSeconds = plateAgeMillionYears * millionYearSeconds;
        refreshDerivedCrustCellProperties(cell);
        refreshCrustTemperatureAndRadiogenicFlux(cell, 0.0);
        std::vector<SecularThermalCellState> thermal(cellCount,
                                                     {.mantlePotentialTemperatureKelvin = donorKelvin,
                                                      .surfaceTemperatureKelvin = surfaceKelvin,
                                                      .mantleMeltFraction = computeMantleMeltFraction(donorKelvin),
                                                      .geothermalHeatFluxWattsPerSquareMeter = 100.0,
                                                      .mantleToCrustHeatFluxWattsPerSquareMeter = 100.0,
                                                      .thermalLithosphereThicknessMeters = 5'000.0});
        thermal[0U].mantleUpwellingVelocityMetersPerSecond = 0.08 / secondsPerYear;
        std::vector<double> upperMasses(cellCount, baseUpperMass),
            upperEnthalpies(cellCount, columnEnthalpy(donorKelvin, baseUpperMass)),
            upperRadiogenic(cellCount, baseUpperMass), lowerRadiogenic(cellCount, baseUpperMass);
        MantleCrustThermalCoupling coupling{baseUpperMass,  0.0, upperMasses, upperEnthalpies, upperRadiogenic,
                                            lowerRadiogenic};
        CrustSubcycleWorkspace workspace{};
        prepareCrustSubcycleWorkspace(workspace, cellCount);
        workspace.upperSpecificEnthalpy.assign(cellCount, upperEnthalpies[0U] / baseUpperMass);
        workspace.upperSpecificRadiogenic.assign(cellCount, 1.0);
        workspace.remainingUpperRadiogenicBudgetKilograms.assign(cellCount, 0.25 * baseUpperMass * cellArea);
        CrustSubcycleRates rates{};
        auto accumulators = prepareCrustStepRateAccumulators(workspace, cellCount, grid->edges.size());
        double availableMantle = mantleTotalMassKilograms;
        const bool stepSucceeded =
            applyCrustLocalProcessesAndFinalize(*grid, thermal, makeCrustTransportDeltas(workspace), standardGravity,
                                                durationMillionYears * millionYearSeconds,
                                                (plateAgeMillionYears + durationMillionYears) * millionYearSeconds,
                                                availableMantle, crust, &coupling, rates, accumulators);
        finalPlateAgeOutput = cell.plateThermalAgeSeconds / millionYearSeconds;
        return stepSucceeded ? (accumulators.cellHotspotAddedKilograms[0U] * inverseArea / basaltDensity) : -1.0;
    };
    const auto coupledNominal = evaluateColumn({}), uncoupledNominal = evaluateColumn({.coupled = false}),
               coupledYoung = evaluateColumn({.plateAgeMillionYears = 0.0, .coupled = true}),
               uncoupledYoung = evaluateColumn({.plateAgeMillionYears = 0.0, .coupled = false});
    double agedFilmAgeBelow = 0.0, agedFilmAgeAbove = 0.0, plateAgeTen = 0.0, plateAgeTenPointTwo = 0.0;
    const double agedFilmBelow = runFinalized(0.9e-6, 2'200.0, 1'700.0, 300.0, 100.0, 1.0, agedFilmAgeBelow),
                 agedFilmAbove = runFinalized(1.1e-6, 2'200.0, 1'700.0, 300.0, 100.0, 1.0, agedFilmAgeAbove);
    const double hotspotTen = runFinalized(2'000.0 * basaltDensity, 2'150.0, 1'900.0, 1'850.0, 50.0, 10.0, plateAgeTen),
                 hotspotTenPointTwo =
                     runFinalized(2'000.0 * basaltDensity, 2'150.0, 1'900.0, 1'850.0, 50.0, 10.2, plateAgeTenPointTwo);
    const double coldRemoteBasalt = runRemoteState(1'450.0, 1'450.0);
    requireSimulationCondition(
        failureCount,
        coldRemoteBasalt > eightKilometerMass && coldRemoteBasalt == runRemoteState(1'900.0, 1'900.0) &&
            std::abs(coupledNominal.addedBasaltMeters - uncoupledNominal.addedBasaltMeters) < 1.0e-9 &&
            std::abs(coupledYoung.addedBasaltMeters - uncoupledYoung.addedBasaltMeters) < 1.0e-9 &&
            agedFilmBelow > 100.0 && std::abs(agedFilmAbove - agedFilmBelow) < 1.0e-9 &&
            std::abs(agedFilmAgeBelow - 1.0) < 1.0e-6 && std::abs(agedFilmAgeAbove - 1.0) < 1.0e-6 &&
            evaluateColumn({1'900.0, 2'100.0, 2'200.0, 1.1e-6, 100.0, 0.08, baseUpperMass, 1.0e6, 1, false})
                    .addedBasaltMeters == 0.0 &&
            hotspotTen > 0.0 && std::abs(hotspotTenPointTwo / hotspotTen - 1.02) < 2.0e-3 &&
            std::abs(plateAgeTen - 10.0) < 1.0e-6 && std::abs(plateAgeTenPointTwo - 10.2) < 1.0e-6,
        "Hotspot volcanism is remote-invariant, matches coupled/uncoupled parity on old & young plates, is continuous "
        "across 1e-6 kg/m^2 films with 100 Myr advected age, and resets plateThermalAgeSeconds after remelting");
    // 3. No 5/22 km jumps, small-transfer binary64 exactness (9,000 & 10 kg out of 2e19 kg), RK2 & Rayleigh halving.
    const auto thinBelowFive = evaluateColumn({.basaltMass = 4'999.9 * basaltDensity, .plateAgeMillionYears = 0.0}),
               thinAboveFive = evaluateColumn({.basaltMass = 5'000.1 * basaltDensity, .plateAgeMillionYears = 0.0}),
               extremeExhaustion = evaluateColumn({.donorMass = 1'000.0, .durationYears = 1.0e12}),
               midpointOne = evaluateColumn(
                   {1'900.0, 300.0, 700.0, 33'000.0 * basaltDensity, 0.0, 0.40, baseUpperMass, 5.0e6, 1, false}),
               midpointReference = evaluateColumn(
                   {1'900.0, 300.0, 700.0, 33'000.0 * basaltDensity, 0.0, 0.40, baseUpperMass, 5.0e6, 1'024, false}),
               oneStep = evaluateColumn({.donorMass = 5.0 * coupledNominal.addedBasaltMass, .substeps = 1}),
               twoSteps = evaluateColumn({.donorMass = 5.0 * coupledNominal.addedBasaltMass, .substeps = 2});
    const double expectedRayleigh = (5.0 * coupledNominal.addedBasaltMass) * (1.0 - std::pow(0.8, 3.0));
    requireSimulationCondition(
        failureCount,
        thinBelowFive.addedBasaltMeters > 0.0 && thinAboveFive.addedBasaltMeters > 0.0 &&
            std::abs(thinBelowFive.addedBasaltMeters - thinAboveFive.addedBasaltMeters) < 1.0e-2 &&
            evaluateColumn({1'920.0, 300.0, 900.0, 25'000.0 * basaltDensity, 40.0}).addedBasaltMeters > 0.0 &&
            evaluateColumn({.donorKelvin = 2'080.5, .plateAgeMillionYears = 20.0}).addedBasaltMeters == 0.0 &&
            extremeExhaustion.remainingUpperMass > 0.0 && extremeExhaustion.remainingUpperEnthalpy > 0.0 &&
            extremeExhaustion.maximumRelativeDrift < 1.0e-13 &&
            std::abs(midpointOne.addedBasaltMeters - midpointReference.addedBasaltMeters) <
                2.0e-3 * midpointReference.addedBasaltMeters &&
            std::abs(twoSteps.addedBasaltMass - oneStep.addedBasaltMass) < 1.0e-3 * oneStep.addedBasaltMass &&
            std::abs(twoSteps.addedRadiogenic - oneStep.addedRadiogenic) < 1.0e-3 * oneStep.addedRadiogenic &&
            std::abs(oneStep.addedRadiogenic - expectedRayleigh) < 1.0e-4 * expectedRayleigh,
        "Hotspot volcanism has no 5/22 km jumps, <0.2% 5 Myr halving error, positive extreme donor remainder, and "
        "exact Rayleigh HPE");
}

} // namespace derivean::simulation::test
