#pragma once

#include "CrustAnatexisUnitTests.hpp"
#include "SimulationTestSupport.hpp"
#include "crust-evolution/constant/CrustEvolutionConstants.hpp"
#include "crust-evolution/fn/AdvanceCrustEvolution.hpp"
#include "crust-evolution/fn/ApplyCrustLocalProcesses.hpp"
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

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <vector>

namespace derivean::simulation::test {

// Coupled anatexis integration, real 2-cell edge transport (with age-moment conservation), and late-cell NaN atomic
// rollback verification (#398).
inline void verifyCrustAnatexisCouplingAndTransportUnitLaws(int& failureCount) {
    using namespace crustEvolution;
    using namespace secularThermal;

    constexpr double secondsPerYear = chronology::secondsPerJulianYear, millionYearSeconds = 1.0e6 * secondsPerYear,
                     standardGravity = gravity::standardGravityMetersPerSecondSquared,
                     basaltDensity = oceanicBasaltDensityKilogramsPerCubicMeter,
                     felsicDensity = continentalFelsicDensityKilogramsPerCubicMeter, fortyFiveKilometers = 45'000.0;
    const auto grid = sphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(
        sphere::coarsePostImpactSubdivisionLevel, planetReferenceRadiusMeters);
    const std::size_t cellCount = grid->totalCellCount;
    const double cellArea = grid->cellAreasSquareMeters[0U],
                 mantleColumnMass = mantleTotalMassKilograms / grid->totalSurfaceAreaSquareMeters,
                 baseUpperMass = upperMantleMassFraction * mantleColumnMass,
                 lowerColumnMass = lowerMantleMassFraction * mantleColumnMass;
    const auto columnEnthalpy = computeMantleColumnEnthalpyJoulesPerSquareMeter;

    const auto seedBasaltCell = [&](CrustCellState& cell, double thicknessMeters, double temperatureKelvin,
                                    double rockAgeMillionYears = 100.0) {
        const double cellMass = thicknessMeters * basaltDensity;
        cell.oceanicBasaltMassPerSquareMeter = cellMass;
        cell.crustColumnEnthalpyJoulesPerSquareMeter = columnEnthalpy(temperatureKelvin, cellMass);
        cell.oceanicBasaltRadiogenicMassPerSquareMeter = 3.0 * cellMass;
        cell.plateThermalAgeSeconds = 10.0 * millionYearSeconds;
        cell.lithosphereAgeSeconds = rockAgeMillionYears * millionYearSeconds;
        refreshDerivedCrustCellProperties(cell);
        refreshCrustTemperatureAndRadiogenicFlux(cell, 0.0);
    };

    struct CoupledRunResult {
        double felsicMeters = -1.0, recycledBasalt = 0.0, finalAgeMillionYears = 0.0, maximumDrift = 1.0;
    };

    const auto runLocal = [&](double startThicknessMeters, double startCrustKelvin, double mantleKelvin,
                              double inflowMeters, double inflowKelvin, double upwellingMetersPerYear,
                              double durationYears) {
        auto crust = initializeCrustPlanetState(*grid, mantleTotalMassKilograms);
        seedBasaltCell(crust.cells[0U], startThicknessMeters, startCrustKelvin);
        const double startMass = startThicknessMeters * basaltDensity;
        std::vector<SecularThermalCellState> thermal(cellCount,
                                                     {.mantlePotentialTemperatureKelvin = mantleKelvin,
                                                      .surfaceTemperatureKelvin = 300.0,
                                                      .mantleMeltFraction = computeMantleMeltFraction(mantleKelvin),
                                                      .thermalLithosphereThicknessMeters = 20'000.0});
        thermal[0U].mantleUpwellingVelocityMetersPerSecond = upwellingMetersPerYear / secondsPerYear;
        const double upperColumnEnthalpy = columnEnthalpy(mantleKelvin, baseUpperMass);
        std::vector<double> upperMasses(cellCount, baseUpperMass), upperEnthalpies(cellCount, upperColumnEnthalpy),
            upperRadiogenic(cellCount, baseUpperMass), lowerRadiogenic(cellCount, baseUpperMass);
        MantleCrustThermalCoupling coupling{baseUpperMass,  0.0, upperMasses, upperEnthalpies, upperRadiogenic,
                                            lowerRadiogenic};
        CrustSubcycleWorkspace workspace{};
        prepareCrustSubcycleWorkspace(workspace, cellCount);
        workspace.upperSpecificEnthalpy.assign(cellCount, upperColumnEnthalpy / baseUpperMass);
        workspace.upperSpecificRadiogenic.assign(cellCount, 1.0);
        workspace.remainingUpperRadiogenicBudgetKilograms.assign(cellCount, 0.25 * baseUpperMass * cellArea);
        const double inflowMass = inflowMeters * basaltDensity,
                     inflowEnthalpy = columnEnthalpy(inflowKelvin, inflowMass);
        workspace.basaltDeltaKilograms[0U] = inflowMass * cellArea;
        workspace.crustEnthalpyDeltaJoules[0U] = inflowEnthalpy * cellArea;
        workspace.basaltRadiogenicDeltaKilograms[0U] = 3.0 * inflowMass * cellArea;
        const double startEnthalpy = crust.cells[0U].crustColumnEnthalpyJoulesPerSquareMeter;
        const double initialMass = (startMass + inflowMass + baseUpperMass) * cellArea,
                     initialEnthalpy = (startEnthalpy + inflowEnthalpy + upperColumnEnthalpy) * cellArea,
                     initialRadiogenic = (3.0 * (startMass + inflowMass) + baseUpperMass) * cellArea;
        CrustSubcycleRates rates{};
        auto accumulators = prepareCrustStepRateAccumulators(workspace, cellCount, grid->edges.size());
        double availableMantle = mantleTotalMassKilograms;
        const bool stepSucceeded = applyCrustLocalProcessesAndFinalize(
            *grid, thermal, makeCrustTransportDeltas(workspace), standardGravity, durationYears * secondsPerYear,
            (100.0e6 + durationYears) * secondsPerYear, availableMantle, crust, &coupling, rates, accumulators);
        const auto& cell = crust.cells[0U];
        const double finalMass = (computeCrustColumnMassKilogramsPerSquareMeter(cell) + upperMasses[0U]) * cellArea,
                     finalEnthalpy = (cell.crustColumnEnthalpyJoulesPerSquareMeter + upperEnthalpies[0U]) * cellArea,
                     finalRadiogenic =
                         (computeCrustRadiogenicMassPerSquareMeter(cell) + upperRadiogenic[0U]) * cellArea;
        return CoupledRunResult{stepSucceeded ? (cell.continentalFelsicMassPerSquareMeter / felsicDensity) : -1.0,
                                rates.basaltToMantleRecycledDeltaKilograms,
                                cell.lithosphereAgeSeconds / millionYearSeconds,
                                std::max({std::abs(finalMass - initialMass) / initialMass,
                                          std::abs(finalEnthalpy - initialEnthalpy) / initialEnthalpy,
                                          std::abs(finalRadiogenic - initialRadiogenic) / initialRadiogenic})};
    };
    const auto liquidRun = runLocal(fortyFiveKilometers, 2'450.0, 1'600.0, 0.0, 1'000.0, 0.0, 1'000.0),
               moltenRootRun = runLocal(fortyFiveKilometers, 1'200.0, 1'800.0, 0.0, 1'000.0, 0.0, 1.0e6),
               coldInflow = runLocal(fortyFiveKilometers, 1'350.0, 1'520.0, 10'000.0, 400.0, 0.0, 1.0e6),
               hotInflow = runLocal(fortyFiveKilometers, 1'350.0, 1'520.0, 10'000.0, 1'800.0, 0.0, 1.0e6),
               hotspotControl = runLocal(38'000.0, 1'100.0, 1'600.0, 0.0, 1'000.0, 0.0, 5.0e6),
               hotspotHeated = runLocal(38'000.0, 1'100.0, 1'600.0, 0.0, 1'000.0, 0.40, 5.0e6);
    requireSimulationCondition(
        failureCount,
        liquidRun.felsicMeters == 0.0 && liquidRun.recycledBasalt > 0.0 && liquidRun.maximumDrift < 1.0e-13 &&
            moltenRootRun.felsicMeters == 0.0 && moltenRootRun.recycledBasalt > 0.0 &&
            moltenRootRun.maximumDrift < 1.0e-13 && coldInflow.felsicMeters == 0.0 &&
            coldInflow.maximumDrift < 1.0e-13 && hotInflow.felsicMeters > 0.0 && hotInflow.maximumDrift < 1.0e-13 &&
            hotspotControl.felsicMeters == 0.0 && hotspotControl.recycledBasalt > 0.0 &&
            std::abs(hotspotControl.finalAgeMillionYears - 105.0) < 1.0e-3 && hotspotControl.maximumDrift < 1.0e-13 &&
            hotspotHeated.felsicMeters > 0.0 && hotspotHeated.maximumDrift < 1.0e-13,
        "Liquid crust & molten local roots yield 0 dry anatexis, and coupled inflow/hotspot crossings conserve "
        "budgets (<1e-13) & age");

    // 2. Real active-edge transport across distinct rock ages (40 vs 120 Myr) & late-cell NaN atomic rollback.
    auto transportCrust = initializeCrustPlanetState(*grid, mantleTotalMassKilograms);
    std::vector<double> transportUpperMasses(cellCount, baseUpperMass), transportUpperEnthalpies(cellCount, 0.0),
        transportUpperRadiogenic(cellCount, baseUpperMass), transportLowerRadiogenic(cellCount, lowerColumnMass);
    double initialMass = 0.0, initialEnthalpy = 0.0, initialRadiogenic = 0.0, initialAgeMoment = 0.0;
    for (std::size_t index = 0U; index < cellCount; ++index) {
        const bool isYoung = grid->cellDirections[index].coordinateX >= 0.0;
        const double meters = isYoung ? 12'000.0 : 18'000.0, ageMillionYears = isYoung ? 40.0 : 120.0,
                     cellMass = meters * basaltDensity, area = grid->cellAreasSquareMeters[index];
        auto& cell = transportCrust.cells[index];
        seedBasaltCell(cell, meters, isYoung ? 1'000.0 : 1'200.0, ageMillionYears);
        transportUpperMasses[index] = baseUpperMass - cellMass;
        transportUpperEnthalpies[index] = columnEnthalpy(1'400.0, transportUpperMasses[index]);
        transportUpperRadiogenic[index] = baseUpperMass - 3.0 * cellMass;
        initialMass += (cellMass + transportUpperMasses[index]) * area;
        initialEnthalpy += (cell.crustColumnEnthalpyJoulesPerSquareMeter + transportUpperEnthalpies[index]) * area;
        initialRadiogenic += (3.0 * cellMass + transportUpperRadiogenic[index]) * area;
        initialAgeMoment += (cellMass * area) * (ageMillionYears * millionYearSeconds);
    }
    summarizeCrustPlanetState(*grid, 0.0, transportCrust);
    transportCrust.massLedger.currentMantleMassKilograms -= transportCrust.massLedger.totalOceanicBasaltMassKilograms;
    std::vector<SecularThermalCellState> transportThermal(cellCount, {.mantlePotentialTemperatureKelvin = 1'400.0,
                                                                      .surfaceTemperatureKelvin = 300.0,
                                                                      .thermalLithosphereThicknessMeters = 40'000.0});
    auto rotatingPlate = tectonicPlates::initializeTectonicPlatePlanetState(*grid);
    rotatingPlate.activePlateCount = 1U;
    rotatingPlate.maximumPlateSpeedMetersPerSecond = 0.05 / secondsPerYear;
    rotatingPlate.plates.push_back({.plateIdentifier = 1U,
                                    .cellCount = static_cast<std::uint32_t>(cellCount),
                                    .areaSquareMeters = grid->totalSurfaceAreaSquareMeters,
                                    .areaFraction = 1.0,
                                    .eulerPoleAngularVelocityRadiansPerSecond = {0.0, 3.0e-16, 1.5e-16}});
    for (auto& plateCell : rotatingPlate.cells) {
        plateCell.plateIdentifier = 1U;
    }
    MantleCrustThermalCoupling transportCoupling{lowerColumnMass,          0.0,
                                                 transportUpperMasses,     transportUpperEnthalpies,
                                                 transportUpperRadiogenic, transportLowerRadiogenic};
    const auto initialCells = transportCrust.cells;
    const bool transportSucceeded = advanceCrustEvolutionPlanetState(
        *grid, transportThermal, rotatingPlate, 1'400.0, standardGravity, true, millionYearSeconds,
        121.0 * millionYearSeconds, transportCrust, &transportCoupling);
    double finalMass = 0.0, finalEnthalpy = 0.0, finalRadiogenic = 0.0, finalAgeMoment = 0.0;
    bool observedSignedEdgeExchange = false;
    for (const auto& edge : grid->edges) {
        const std::size_t first = edge.firstCellIndex, second = edge.secondCellIndex;
        if ((grid->cellDirections[first].coordinateX >= 0.0) == (grid->cellDirections[second].coordinateX >= 0.0)) {
            continue;
        }
        const auto &firstBefore = initialCells[first], &firstAfter = transportCrust.cells[first],
                   &secondBefore = initialCells[second], &secondAfter = transportCrust.cells[second];
        const double firstMass =
                         firstAfter.oceanicBasaltMassPerSquareMeter - firstBefore.oceanicBasaltMassPerSquareMeter,
                     secondMass =
                         secondAfter.oceanicBasaltMassPerSquareMeter - secondBefore.oceanicBasaltMassPerSquareMeter,
                     firstEnthalpy = firstAfter.crustColumnEnthalpyJoulesPerSquareMeter -
                                     firstBefore.crustColumnEnthalpyJoulesPerSquareMeter,
                     secondEnthalpy = secondAfter.crustColumnEnthalpyJoulesPerSquareMeter -
                                      secondBefore.crustColumnEnthalpyJoulesPerSquareMeter,
                     firstRadiogenic = firstAfter.oceanicBasaltRadiogenicMassPerSquareMeter -
                                       firstBefore.oceanicBasaltRadiogenicMassPerSquareMeter,
                     secondRadiogenic = secondAfter.oceanicBasaltRadiogenicMassPerSquareMeter -
                                        secondBefore.oceanicBasaltRadiogenicMassPerSquareMeter,
                     firstMoment = firstAfter.oceanicBasaltMassPerSquareMeter *
                                       (firstAfter.lithosphereAgeSeconds - millionYearSeconds) -
                                   firstBefore.oceanicBasaltMassPerSquareMeter * firstBefore.lithosphereAgeSeconds,
                     secondMoment = secondAfter.oceanicBasaltMassPerSquareMeter *
                                        (secondAfter.lithosphereAgeSeconds - millionYearSeconds) -
                                    secondBefore.oceanicBasaltMassPerSquareMeter * secondBefore.lithosphereAgeSeconds;
        if (firstMass * secondMass < -1.0e10 && firstEnthalpy * secondEnthalpy < 0.0 &&
            firstRadiogenic * secondRadiogenic < 0.0 && firstMoment * secondMoment < 0.0) {
            observedSignedEdgeExchange = true;
            break;
        }
    }
    for (std::size_t index = 0U; index < cellCount; ++index) {
        const auto& cell = transportCrust.cells[index];
        const double area = grid->cellAreasSquareMeters[index],
                     crustMass = computeCrustColumnMassKilogramsPerSquareMeter(cell);
        finalMass += (crustMass + transportUpperMasses[index]) * area;
        finalEnthalpy += (cell.crustColumnEnthalpyJoulesPerSquareMeter + transportUpperEnthalpies[index]) * area;
        finalRadiogenic += (computeCrustRadiogenicMassPerSquareMeter(cell) + transportUpperRadiogenic[index]) * area;
        finalAgeMoment += (crustMass * area) * (cell.lithosphereAgeSeconds - millionYearSeconds);
    }
    auto rollbackCrust = transportCrust;
    auto rollbackMasses = transportUpperMasses, rollbackEnthalpies = transportUpperEnthalpies,
         rollbackRadiogenic = transportUpperRadiogenic;
    MantleCrustThermalCoupling rollbackCoupling{
        lowerColumnMass, 0.0, rollbackMasses, rollbackEnthalpies, rollbackRadiogenic, transportLowerRadiogenic};
    transportThermal[cellCount - 1U].surfaceTemperatureKelvin = std::numeric_limits<double>::quiet_NaN();
    const bool rejectedLateNotANumber = !advanceCrustEvolutionPlanetState(
        *grid, transportThermal, rotatingPlate, 1'400.0, standardGravity, true, millionYearSeconds,
        122.0 * millionYearSeconds, rollbackCrust, &rollbackCoupling);
    const bool bitIdenticalRollback = rollbackMasses == transportUpperMasses &&
                                      rollbackEnthalpies == transportUpperEnthalpies &&
                                      rollbackRadiogenic == transportUpperRadiogenic &&
                                      areCrustPlanetStatesBitIdentical(rollbackCrust, transportCrust);
    requireSimulationCondition(
        failureCount,
        transportSucceeded && observedSignedEdgeExchange && std::abs(finalMass - initialMass) < 1.0e-13 * initialMass &&
            std::abs(finalEnthalpy - initialEnthalpy) < 1.0e-13 * initialEnthalpy &&
            std::abs(finalRadiogenic - initialRadiogenic) < 1.0e-13 * initialRadiogenic &&
            std::abs(finalAgeMoment - initialAgeMoment) < 1.0e-12 * initialAgeMoment && rejectedLateNotANumber &&
            bitIdenticalRollback,
        "Active-edge transport matches signed donor/receiver deltas, conserves mass/enthalpy/HPE/age-moment (<1e-12), "
        "and late not-a-number rejects atomically with complete bit-identical state");
}

} // namespace derivean::simulation::test
