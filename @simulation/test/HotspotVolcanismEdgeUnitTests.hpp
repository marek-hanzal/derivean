#pragma once

#include "SimulationTestSupport.hpp"
#include "crust-evolution/constant/CrustEvolutionConstants.hpp"
#include "crust-evolution/fn/AdvanceCrustEvolution.hpp"
#include "crust-evolution/fn/ApplyCrustLocalProcesses.hpp"
#include "crust-evolution/fn/ApplyHotspotPlumeVolcanism.hpp"
#include "crust-evolution/fn/EvaluateCrustBoundaries.hpp"
#include "crust-evolution/fn/EvaluateCrustThermalProperties.hpp"
#include "crust-evolution/fn/PrepareCrustSubcycleWorkspace.hpp"
#include "gravity/constant/StandardGravity.hpp"
#include "planet-chronology/constant/PlanetGenerationTime.hpp"
#include "secular-thermal/constant/SecularThermalConstants.hpp"
#include "secular-thermal/fn/EvaluateMantleEnthalpy.hpp"
#include "sphere/constant/PlanetaryGridResolution.hpp"
#include "sphere/fn/BuildVoronoiSphereGrid.hpp"
#include "tectonic-plates/fn/AdvanceTectonicPlates.hpp"

#include <array>
#include <cmath>
#include <cstddef>
#include <vector>

namespace derivean::simulation::test {

// Saturation monotonicity & continuity across upwelling/temperature/duration, thin-crust stationary plate-age
// invariance, active-quench aged-film continuity, mutually representable small transfers, and sequential ridge+hotspot
// depleted-donor radiogenic accounting (#397).
inline void verifyHotspotVolcanismEdgeAndSaturationLaws(int& failureCount) {
    using namespace crustEvolution;
    using namespace secularThermal;

    constexpr double secondsPerYear = chronology::secondsPerJulianYear, millionYearSeconds = 1.0e6 * secondsPerYear,
                     standardGravity = gravity::standardGravityMetersPerSecondSquared,
                     basaltDensity = oceanicBasaltDensityKilogramsPerCubicMeter;
    const auto grid = sphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(
        sphere::coarsePostImpactSubdivisionLevel, planetReferenceRadiusMeters);
    const std::size_t cellCount = grid->totalCellCount;
    const double cellArea = grid->cellAreasSquareMeters[0U], inverseArea = grid->cellInverseAreasPerSquareMeter[0U],
                 mantleColumnMass = mantleTotalMassKilograms / grid->totalSurfaceAreaSquareMeters,
                 baseUpperMass = upperMantleMassFraction * mantleColumnMass;
    const auto columnEnthalpy = computeMantleColumnEnthalpyJoulesPerSquareMeter;

    // 1. Saturation monotonicity & continuity across upwelling velocity, donor temperature, and step duration.
    const auto evaluateUncoupledMeters = [&](double startMeters, double plateAgeMillionYears, double donorKelvin,
                                             double upwellingMetersPerYear, double durationYears, int substeps) {
        SecularThermalCellState thermal{.mantlePotentialTemperatureKelvin = donorKelvin,
                                        .surfaceTemperatureKelvin = 300.0,
                                        .mantleMeltFraction = computeMantleMeltFraction(donorKelvin),
                                        .mantleUpwellingVelocityMetersPerSecond =
                                            upwellingMetersPerYear / secondsPerYear};
        double availableMantle = mantleTotalMassKilograms, basalt = startMeters * basaltDensity * cellArea,
               crustEnthalpy = 0.0, basaltRadiogenic = 0.0, upperMass = baseUpperMass * cellArea, upperEnthalpy = 0.0,
               upperRadiogenic = upperMass, budget = upperMass;
        const double startBasalt = basalt,
                     stepSeconds = (durationYears * secondsPerYear) / static_cast<double>(substeps);
        for (int stepIndex = 0; stepIndex < substeps; ++stepIndex) {
            const double added = applyHotspotPlumeVolcanism(
                thermal, 700.0, plateAgeMillionYears * millionYearSeconds, standardGravity, cellArea, inverseArea,
                stepSeconds, false, budget, availableMantle, basalt, 0.0, 0.0, crustEnthalpy, basaltRadiogenic,
                upperMass, upperEnthalpy, upperRadiogenic);
            if (!std::isfinite(added) || added < 0.0) {
                return -1.0;
            }
        }
        return ((basalt - startBasalt) * inverseArea) / basaltDensity;
    };
    constexpr std::array upwellingSweep{0.08, 0.09702, 0.09703, 0.10, 0.20};
    bool upwellingMonotone = true;
    double previousUpwelling = -1.0;
    for (const double speed : upwellingSweep) {
        const double single = evaluateUncoupledMeters(0.0, 100.0, 1'700.0, speed, 1.0e6, 1);
        const double reference = evaluateUncoupledMeters(0.0, 100.0, 1'700.0, speed, 1.0e6, 64);
        upwellingMonotone &= single > previousUpwelling && std::abs(single - reference) < 2.5e-2 * reference;
        previousUpwelling = single;
    }
    const double crossUpwellingDelta = std::abs(evaluateUncoupledMeters(0.0, 100.0, 1'700.0, 0.09703, 1.0e6, 1) -
                                                evaluateUncoupledMeters(0.0, 100.0, 1'700.0, 0.09702, 1.0e6, 1));
    constexpr std::array temperatureSweep{1'650.0, 1'660.0, 1'700.0, 1'702.0, 1'705.0, 1'710.0};
    bool temperatureMonotone = true;
    double previousTemperature = -1.0;
    for (const double donorKelvin : temperatureSweep) {
        const double single = evaluateUncoupledMeters(0.0, 100.0, donorKelvin, 0.10, 1.0e6, 1);
        const double reference = evaluateUncoupledMeters(0.0, 100.0, donorKelvin, 0.10, 1.0e6, 64);
        temperatureMonotone &= single > previousTemperature && std::abs(single - reference) < 2.5e-2 * reference;
        previousTemperature = single;
    }
    constexpr std::array thinDurationSweep{200'000.0, 500'000.0, 892'588.0, 892'590.0, 1.0e6, 5.0e6};
    bool thinDurationMonotone = true;
    double previousThinDuration = -1.0;
    for (const double years : thinDurationSweep) {
        const double single = evaluateUncoupledMeters(75.0, 100.0, 1'750.0, 0.40, years, 1);
        const double reference = evaluateUncoupledMeters(75.0, 100.0, 1'750.0, 0.40, years, 64);
        thinDurationMonotone &= single > previousThinDuration && std::abs(single - reference) < 2.5e-2 * reference;
        previousThinDuration = single;
    }
    const double thickOnset =
        computeLidBaseDecompressionMeltOnsetPotentialTemperatureKelvin(65'000.0 * basaltDensity * standardGravity) +
        10.0;
    const double thickBefore = evaluateUncoupledMeters(65'000.0, 0.0, thickOnset, 0.40, 173.344e6, 1),
                 thickAfter = evaluateUncoupledMeters(65'000.0, 0.0, thickOnset, 0.40, 173.345e6, 1),
                 thickReference = evaluateUncoupledMeters(65'000.0, 0.0, thickOnset, 0.40, 173.345e6, 64);
    requireSimulationCondition(
        failureCount,
        upwellingMonotone && crossUpwellingDelta < 0.05 && temperatureMonotone && thinDurationMonotone &&
            thickAfter >= thickBefore && (thickAfter - thickBefore) < 0.5 &&
            std::abs(thickAfter - thickReference) < 2.0e-2 * thickReference,
        "Harmonic-implicit hotspot integrator is strictly monotone, C^0 across saturation in w/T/dt, and <2.5% vs "
        "64-step");

    // 2. Stationary 50 m solid crust preserves plateThermalAgeSeconds across 1/2/8/16 substeps + 1,900 K aged-film
    //    quench continuity.
    const auto runStationaryThinPlateAge = [&](int substeps) {
        auto crust = initializeCrustPlanetState(*grid, mantleTotalMassKilograms);
        const double fiftyMeterMass = 50.0 * basaltDensity;
        for (auto& cell : crust.cells) {
            cell.oceanicBasaltMassPerSquareMeter = fiftyMeterMass;
            cell.crustMeanTemperatureKelvin = 500.0;
            cell.lithosphereAgeSeconds = cell.plateThermalAgeSeconds = 100.0 * millionYearSeconds;
            refreshDerivedCrustCellProperties(cell);
        }
        summarizeCrustPlanetState(*grid, 0.0, crust);
        crust.massLedger.currentMantleMassKilograms -= crust.massLedger.totalOceanicBasaltMassKilograms;
        std::vector<SecularThermalCellState> thermal(cellCount, {.mantlePotentialTemperatureKelvin = 1'400.0,
                                                                 .surfaceTemperatureKelvin = 300.0,
                                                                 .thermalLithosphereThicknessMeters = 40'000.0});
        const auto plates = tectonicPlates::initializeTectonicPlatePlanetState(*grid);
        const double sliceSeconds = millionYearSeconds / static_cast<double>(substeps);
        for (int index = 0; index < substeps; ++index) {
            if (!advanceCrustEvolutionPlanetState(*grid, thermal, plates, 1'400.0, standardGravity, true, sliceSeconds,
                                                  (100.0 + (index + 1.0) / substeps) * millionYearSeconds, crust)) {
                return -1.0;
            }
        }
        return crust.cells[0U].plateThermalAgeSeconds / millionYearSeconds;
    };
    const auto runActiveQuenchFilm = [&](double startBasaltMass, double& finalBasaltMetersOutput,
                                         double& finalAgeMillionYearsOutput) {
        auto crust = initializeCrustPlanetState(*grid, mantleTotalMassKilograms);
        auto& cell = crust.cells[0U];
        cell.oceanicBasaltMassPerSquareMeter = cell.oceanicBasaltRadiogenicMassPerSquareMeter = startBasaltMass;
        cell.crustColumnEnthalpyJoulesPerSquareMeter = columnEnthalpy(2'200.0, startBasaltMass);
        cell.plateThermalAgeSeconds = 100.0 * millionYearSeconds;
        refreshDerivedCrustCellProperties(cell);
        refreshCrustTemperatureAndRadiogenicFlux(cell, 0.0);
        std::vector<SecularThermalCellState> thermal(cellCount,
                                                     {.mantlePotentialTemperatureKelvin = 1'900.0,
                                                      .surfaceTemperatureKelvin = 300.0,
                                                      .mantleMeltFraction = computeMantleMeltFraction(1'900.0),
                                                      .geothermalHeatFluxWattsPerSquareMeter = 100.0,
                                                      .mantleToCrustHeatFluxWattsPerSquareMeter = 100.0,
                                                      .thermalLithosphereThicknessMeters = 5'000.0});
        thermal[0U].mantleUpwellingVelocityMetersPerSecond = 0.08 / secondsPerYear;
        std::vector<double> upperMasses(cellCount, baseUpperMass),
            upperEnthalpies(cellCount, columnEnthalpy(1'900.0, baseUpperMass)),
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
        const bool stepSucceeded = applyCrustLocalProcessesAndFinalize(
            *grid, thermal, makeCrustTransportDeltas(workspace), standardGravity, millionYearSeconds,
            101.0 * millionYearSeconds, availableMantle, crust, &coupling, rates, accumulators);
        finalBasaltMetersOutput = cell.oceanicBasaltMassPerSquareMeter / basaltDensity;
        finalAgeMillionYearsOutput = cell.plateThermalAgeSeconds / millionYearSeconds;
        return stepSucceeded ? (accumulators.cellHotspotAddedKilograms[0U] * inverseArea / basaltDensity) : -1.0;
    };
    double quenchBasaltBelow = 0.0, quenchBasaltAbove = 0.0, quenchAgeBelow = 0.0, quenchAgeAbove = 0.0;
    const double quenchHotspotBelow = runActiveQuenchFilm(0.9e-6, quenchBasaltBelow, quenchAgeBelow),
                 quenchHotspotAbove = runActiveQuenchFilm(1.1e-6, quenchBasaltAbove, quenchAgeAbove);
    requireSimulationCondition(
        failureCount,
        std::abs(runStationaryThinPlateAge(1) - 101.0) < 1.0e-9 &&
            std::abs(runStationaryThinPlateAge(2) - 101.0) < 1.0e-9 &&
            std::abs(runStationaryThinPlateAge(8) - 101.0) < 1.0e-9 &&
            std::abs(runStationaryThinPlateAge(16) - 101.0) < 1.0e-9 && quenchBasaltBelow > 3'000.0 &&
            std::abs(quenchBasaltAbove - quenchBasaltBelow) < 1.0e-6 && quenchHotspotBelow > 100.0 &&
            std::abs(quenchHotspotAbove - quenchHotspotBelow) < 1.0e-6 && std::abs(quenchAgeBelow - 1.0) < 1.0e-6 &&
            std::abs(quenchAgeAbove - 1.0) < 1.0e-6,
        "Stationary 50 m plate age stays invariant across 1/2/8/16 substeps and 1,900 K quenching films are "
        "continuous across 1e-6 kg/m^2");

    // 3. Mutually representable binary64 small transfers (donor+receiver mass/enthalpy/HPE) & sequential ridge+hotspot.
    constexpr double smallSpecific = 2.125e6;

    struct SmallTransferResult {
        double added = 0.0, receiverDelta = 0.0, donorDelta = 0.0, enthalpy = 0.0, radiogenic = 0.0;
    };

    const auto runMutualTransfer = [&](double startThicknessMeters, double targetKilograms) {
        SecularThermalCellState thermal{.mantlePotentialTemperatureKelvin = 1'700.0,
                                        .surfaceTemperatureKelvin = 300.0,
                                        .mantleUpwellingVelocityMetersPerSecond = 0.08 / secondsPerYear};
        const double startBasalt = startThicknessMeters * basaltDensity * cellArea;
        double availableMantle = 1.0e24, basalt = startBasalt, crustEnthalpy = 0.0, basaltRadiogenic = 0.0,
               upperMass = 2.0e19, upperRadiogenic = 2.0e19, budget = 1.0e19, upperEnthalpy = upperMass * smallSpecific;
        const double referenceRate =
            applyHotspotPlumeVolcanism(thermal, 700.0, 0.0, standardGravity, cellArea, inverseArea, 1.0e5, false,
                                       budget, availableMantle, basalt, 0.0, 0.0, crustEnthalpy, basaltRadiogenic,
                                       upperMass, upperEnthalpy, upperRadiogenic) /
            1.0e5;
        basalt = startBasalt;
        availableMantle = 1.0e24;
        const double added = applyHotspotPlumeVolcanism(thermal, 700.0, 0.0, standardGravity, cellArea, inverseArea,
                                                        referenceRate > 0.0 ? (targetKilograms / referenceRate) : 0.0,
                                                        true, budget, availableMantle, basalt, 0.0, 0.0, crustEnthalpy,
                                                        basaltRadiogenic, upperMass, upperEnthalpy, upperRadiogenic);
        return SmallTransferResult{added, basalt - startBasalt, 2.0e19 - upperMass, crustEnthalpy, basaltRadiogenic};
    };
    const auto thinTransfer = runMutualTransfer(100.0, 9'000.0), zeroTransfer = runMutualTransfer(8'000.0, 9'000.0),
               thickTransfer = runMutualTransfer(8'000.0, 80'000.0);
    double sequentialUpperMass = 9.0e19, sequentialUpperEnthalpy = sequentialUpperMass * smallSpecific,
           sequentialUpperRadiogenic = 7.5e19, sequentialBudget = 0.0, sequentialBasalt = 1.0e19,
           sequentialCrustEnthalpy = sequentialBasalt * smallSpecific, sequentialBasaltRadiogenic = 2.5e19,
           sequentialAvailableMantle = 1.0e24;
    const double hotspotAfterRidge = applyHotspotPlumeVolcanism(
        {.mantlePotentialTemperatureKelvin = 1'750.0,
         .surfaceTemperatureKelvin = 300.0,
         .mantleUpwellingVelocityMetersPerSecond = 0.40 / secondsPerYear},
        700.0, 0.0, standardGravity, cellArea, inverseArea, 5.0 * millionYearSeconds, true, sequentialBudget,
        sequentialAvailableMantle, sequentialBasalt, 0.0, 0.0, sequentialCrustEnthalpy, sequentialBasaltRadiogenic,
        sequentialUpperMass, sequentialUpperEnthalpy, sequentialUpperRadiogenic);
    requireSimulationCondition(
        failureCount,
        thinTransfer.added > 0.0 && thinTransfer.receiverDelta == thinTransfer.added &&
            thinTransfer.donorDelta == thinTransfer.added && thinTransfer.radiogenic > 0.0 &&
            std::abs(thinTransfer.enthalpy / thinTransfer.added - smallSpecific) < 1.0e-12 * smallSpecific &&
            zeroTransfer.added == 0.0 && zeroTransfer.receiverDelta == 0.0 && zeroTransfer.donorDelta == 0.0 &&
            zeroTransfer.enthalpy == 0.0 && zeroTransfer.radiogenic == 0.0 && thickTransfer.added > 0.0 &&
            thickTransfer.receiverDelta == thickTransfer.added && thickTransfer.donorDelta == thickTransfer.added &&
            thickTransfer.radiogenic > 0.0 &&
            std::abs(thickTransfer.enthalpy / thickTransfer.added - smallSpecific) < 1.0e-12 * smallSpecific &&
            hotspotAfterRidge > 0.0 && sequentialUpperRadiogenic >= 0.0 && sequentialBudget == 0.0 &&
            std::abs((sequentialBasaltRadiogenic + sequentialUpperRadiogenic) - 1.0e20) < 1.0e-13 * 1.0e20,
        "Mutually representable binary64 small transfers match donor+receiver identically and sequential "
        "ridge+hotspot depletion conserves HPE (<1e-13)");
}

} // namespace derivean::simulation::test
