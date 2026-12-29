#include "SimulationTestSupport.hpp"

#include "chronology/constant/JulianTime.hpp"
#include "column-tectonics/fn/AdvectCrustalColumns.hpp"
#include "column-tectonics/fn/ComputeSlabPullLoad.hpp"
#include "column-tectonics/fn/DifferentiateCrustalColumns.hpp"
#include "planet-columns/SeedPlanetColumnStratigraphyTestHelper.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/ColumnEnthalpy.hpp"
#include "planet-columns/fn/ColumnIsostasy.hpp"
#include "planet-columns/fn/PlanetColumnBalance.hpp"
#include "planet-columns/fn/SyncPlanetColumnStratigraphy.hpp"
#include "planet-evolution/fn/AdvancePlanetColumns.hpp"
#include "planet-evolution/fn/InitializePlanetEvolution.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <vector>

namespace derivean::simulation::test {
namespace {

void checkSubductionSegregatesSurfaceIronIntoCore(int& failures) {
    planetColumns::PlanetParameters parameters{};
    parameters.seed = 11U;
    parameters.subdivisionLevel = 2U;
    parameters.enableAtmosphere = false;
    parameters.uniformInsolationControl = true;
    auto state = planetEvolution::initializePlanetColumns(parameters);
    requireSimulationCondition(failures, state.has_value(), "L2 initializes for trench core-iron subduction check");
    if (!state) {
        return;
    }

    const auto& grid = *state->grid;
    const std::uint32_t columnCount = state->columnCount();
    constexpr double basaltDensity = planetColumns::referenceBasaltDensityKilogramsPerCubicMeter;
    constexpr double felsicDensity = planetColumns::referenceFelsicDensityKilogramsPerCubicMeter;
    constexpr double ironDensity = planetColumns::referenceIronDensityKilogramsPerCubicMeter;
    constexpr double mantleSpecificHeat = planetColumns::mantleSpecificHeatCapacityJoulesPerKilogramKelvin;

    for (std::uint32_t cellIndex = 0U; cellIndex < columnCount; ++cellIndex) {
        const double area = grid.cellAreasSquareMeters[cellIndex];
        const bool isOceanic = grid.cellDirections[cellIndex].coordinateX >= 0.0;
        const double basaltThickness = isOceanic ? 8'000.0 : 10'000.0;
        const double felsicThickness = isOceanic ? 0.0 : 32'000.0;
        const double ironThickness = isOceanic ? 25.0 : 0.0;
        state->basaltMassKilograms[cellIndex] = basaltThickness * basaltDensity * area;
        state->felsicMassKilograms[cellIndex] = felsicThickness * felsicDensity * area;
        state->surfaceIronMassKilograms[cellIndex] = ironThickness * ironDensity * area;
        planetColumns::seedColumnStratigraphyFromBulkScalars(*state, cellIndex);
        const double totalMass = state->basaltMassKilograms[cellIndex] + state->felsicMassKilograms[cellIndex] +
                                 state->surfaceIronMassKilograms[cellIndex];
        const double felsicFraction = state->felsicMassKilograms[cellIndex] / totalMass;
        const double ironFraction = state->surfaceIronMassKilograms[cellIndex] / totalMass;
        state->crustTemperatureKelvin[cellIndex] = 540.0;
        state->crustInternalEnergyJoules[cellIndex] =
            totalMass * planetColumns::crustSpecificEnthalpyJoulesPerKilogram(540.0, felsicFraction, ironFraction);
        state->surfaceTemperatureKelvin[cellIndex] = 290.0;
        state->surfaceLiquidFraction[cellIndex] = 0.0;
        state->lithosphereThicknessMeters[cellIndex] = isOceanic ? 95'000.0 : 120'000.0;
        state->mantleTemperatureKelvin[cellIndex] = 1600.0;
        state->mantleInternalEnergyJoules[cellIndex] =
            state->mantleMassKilograms[cellIndex] * mantleSpecificHeat * 1600.0;
        state->brittleDamage[cellIndex] = 0.85;
        state->relaxedCrustalMassPerAreaKilogramsPerSquareMeter[cellIndex] = totalMass / area;
    }
    planetColumns::computeColumnIsostasy(*state);
    for (std::uint32_t cellIndex = 0U; cellIndex < columnCount; ++cellIndex) {
        state->slabPullLoadKilogramsPerSquareMeter[cellIndex] =
            columnTectonics::computeColumnNegativeBuoyancyKilogramsPerSquareMeter(*state, cellIndex);
    }

    const std::size_t edgeCount = state->edgeCount();
    std::vector<double> edgeNormalVelocity(edgeCount, 0.0);
    std::vector<double> edgeConvergence(edgeCount, 0.0);
    std::vector<double> edgeYield(edgeCount, 0.0);
    std::vector<double> edgeRift(edgeCount, 0.0);
    constexpr double convergenceSpeedMetersPerSecond = 0.06 / chronology::secondsPerJulianYear;
    for (std::size_t edgeIndex = 0U; edgeIndex < edgeCount; ++edgeIndex) {
        const auto& edge = grid.edges[edgeIndex];
        const bool firstOcean = grid.cellDirections[edge.firstCellIndex].coordinateX >= 0.0;
        const bool secondOcean = grid.cellDirections[edge.secondCellIndex].coordinateX >= 0.0;
        if (firstOcean != secondOcean) {
            edgeNormalVelocity[edgeIndex] =
                firstOcean ? convergenceSpeedMetersPerSecond : -convergenceSpeedMetersPerSecond;
            edgeConvergence[edgeIndex] = convergenceSpeedMetersPerSecond;
            edgeYield[edgeIndex] = 0.85;
        }
    }

    const auto before = *state;
    const auto beforeBalance = planetColumns::computePlanetColumnBalance(before);
    auto serialState = before;
    auto parallelState = before;
    columnTectonics::ColumnTectonicsStepSummary serialSummary{};
    columnTectonics::ColumnTectonicsStepSummary parallelSummary{};
    core::WorkQueue workQueue(4U);
    const double durationSeconds = 5.0e6 * chronology::secondsPerJulianYear;
    columnTectonics::advectAndDifferentiateCrustalColumns(serialState, edgeNormalVelocity, durationSeconds, 8U,
                                                          serialSummary, nullptr, edgeRift, nullptr, durationSeconds,
                                                          edgeConvergence, edgeYield);
    columnTectonics::advectAndDifferentiateCrustalColumns(parallelState, edgeNormalVelocity, durationSeconds, 8U,
                                                          parallelSummary, &workQueue, edgeRift, nullptr,
                                                          durationSeconds, edgeConvergence, edgeYield);

    const auto afterBalance = planetColumns::computePlanetColumnBalance(serialState);
    requireSimulationCondition(
        failures,
        serialSummary.segregatedCoreIronMassKilograms > 0.0 &&
            serialSummary.segregatedCoreIronMassKilograms == parallelSummary.segregatedCoreIronMassKilograms &&
            afterBalance.coreMassKilograms > beforeBalance.coreMassKilograms &&
            afterBalance.surfaceIronMassKilograms < beforeBalance.surfaceIronMassKilograms &&
            serialState.core.massKilograms == parallelState.core.massKilograms &&
            serialState.surfaceIronMassKilograms == parallelState.surfaceIronMassKilograms,
        "Convergent trench subduction transfers thin 25 m oceanic surfaceIron into core with 1T == 4T parity");
    requireSimulationCondition(failures, planetColumns::verifyPlanetColumnStep(before, serialState).has_value(),
                               "Convergent trench surfaceIron subduction passes exact VerifyPlanetColumnStep");

    // Verify Moho eclogite delamination also co-segregates dense crustal metallic iron into core conservatively.
    auto delaminationState = before;
    const double firstCellArea = delaminationState.grid->cellAreasSquareMeters[0U];
    delaminationState.basaltMassKilograms[0U] = 45'000.0 * basaltDensity * firstCellArea;
    delaminationState.felsicMassKilograms[0U] = 20'000.0 * felsicDensity * firstCellArea;
    delaminationState.surfaceIronMassKilograms[0U] = 35.0 * ironDensity * firstCellArea;
    planetColumns::seedColumnStratigraphyFromBulkScalars(delaminationState, 0U);
    const double delaminationCrustMass = delaminationState.basaltMassKilograms[0U] +
                                         delaminationState.felsicMassKilograms[0U] +
                                         delaminationState.surfaceIronMassKilograms[0U];
    delaminationState.crustTemperatureKelvin[0U] = 750.0;
    delaminationState.crustInternalEnergyJoules[0U] =
        delaminationCrustMass * planetColumns::crustSpecificEnthalpyJoulesPerKilogram(
                                    750.0, delaminationState.felsicMassKilograms[0U] / delaminationCrustMass,
                                    delaminationState.surfaceIronMassKilograms[0U] / delaminationCrustMass);
    delaminationState.lithosphereThicknessMeters[0U] = 150'000.0;
    delaminationState.mantleTemperatureKelvin[0U] = 1750.0;
    delaminationState.mantleInternalEnergyJoules[0U] =
        delaminationState.mantleMassKilograms[0U] * planetColumns::mantleSpecificEnthalpyJoulesPerKilogram(1750.0);
    delaminationState.surfaceTemperatureKelvin[0U] = 300.0;
    planetColumns::computeColumnIsostasy(delaminationState);
    const auto delaminationBefore = delaminationState;
    columnTectonics::CrustalDifferentiationWorkspace differentiationWorkspace{};
    columnTectonics::ColumnTectonicsStepSummary differentiationSummary{};
    columnTectonics::differentiateCrustalColumnsSubstep(delaminationState, 0.0, 0.40, differentiationWorkspace,
                                                        differentiationSummary, &workQueue);
    requireSimulationCondition(failures,
                               differentiationSummary.segregatedCoreIronMassKilograms > 0.0 &&
                                   delaminationState.core.massKilograms > delaminationBefore.core.massKilograms &&
                                   delaminationState.surfaceIronMassKilograms[0U] <
                                       delaminationBefore.surfaceIronMassKilograms[0U],
                               "Moho delamination co-segregates dense crustal metallic iron into PlanetCoreReservoir");
    requireSimulationCondition(failures,
                               planetColumns::verifyPlanetColumnStep(delaminationBefore, delaminationState).has_value(),
                               "Moho delamination core-iron co-segregation passes exact VerifyPlanetColumnStep");
}

void checkSeedFortyTwoThreeHundredMillionYearNoIronSinkholes(int& failures) {
    planetColumns::PlanetParameters parameters{};
    parameters.seed = 42U;
    parameters.subdivisionLevel = 3U;
    auto initialized = planetEvolution::initializePlanetColumns(parameters);
    requireSimulationCondition(failures, initialized.has_value(), "L3 Seed 42 initializes for 0->300 Myr regression");
    if (!initialized) {
        return;
    }

    auto state = std::move(*initialized);
    const auto initialBalance = planetColumns::computePlanetColumnBalance(state);
    core::WorkQueue workQueue(4U);
    const planetEvolution::PlanetStepInputs inputs{.workQueue = &workQueue, .enableSurfaceErosion = true};
    const double secondsPerMillionYears = 1.0e6 * chronology::secondsPerJulianYear;
    constexpr double ironDensity = planetColumns::referenceIronDensityKilogramsPerCubicMeter;

    const std::vector<double> checkpointsMillionYears{150.0, 200.0, 235.0, 259.0, 272.0, 300.0};
    double elapsedMillionYears = 0.0;
    for (const double checkpointMillionYears : checkpointsMillionYears) {
        while (elapsedMillionYears + 1.0e-6 < checkpointMillionYears) {
            const double stepMillionYears = std::min(checkpointMillionYears - elapsedMillionYears, 15.0);
            const time::PhysicalInterval interval{
                .beginSeconds = time::ExactSeconds{static_cast<std::int64_t>(
                    std::llround(elapsedMillionYears * secondsPerMillionYears))},
                .durationSeconds = time::ExactSeconds{static_cast<std::int64_t>(
                    std::llround(stepMillionYears * secondsPerMillionYears))},
            };
            auto next = planetEvolution::advancePlanetColumns(state, interval, inputs);
            requireSimulationCondition(failures, next.has_value(), "Seed 42 0->300 Myr step succeeds");
            if (!next) {
                return;
            }
            state = std::move(next->columns);
            elapsedMillionYears += stepMillionYears;
        }

        double minimumElevationMeters = 1.0e9;
        double maximumIronThicknessMeters = 0.0;
        double totalSurfaceIronKilograms = 0.0;
        for (std::uint32_t cellIndex = 0U; cellIndex < state.columnCount(); ++cellIndex) {
            minimumElevationMeters = std::min(minimumElevationMeters, state.elevationMeters[cellIndex]);
            const double ironMass = state.surfaceIronMassKilograms[cellIndex];
            totalSurfaceIronKilograms += ironMass;
            const double ironThickness = ironMass / (state.grid->cellAreasSquareMeters[cellIndex] * ironDensity);
            maximumIronThicknessMeters = std::max(maximumIronThicknessMeters, ironThickness);
        }
        requireSimulationCondition(
            failures,
            minimumElevationMeters > -12'000.0 && maximumIronThicknessMeters < 250.0 && totalSurfaceIronKilograms > 0.0,
            "Seed 42 checkpoint retains thin meteoritic iron with zero km slabs or abyssal pits");
    }

    planetColumns::PlanetColumnBalance finalBalance{};
    const auto fullIntervalVerification = planetColumns::verifyPlanetColumnStepFromBalance(
        initialBalance, state, &workQueue, &finalBalance, elapsedMillionYears * secondsPerMillionYears);
    requireSimulationCondition(failures, fullIntervalVerification.has_value(),
                               "Seed 42 0->300 Myr full trajectory closes all 8 mass invariants and 106-bit energy");
    requireSimulationCondition(failures,
                               state.cumulativeSegregatedCoreIronMassKilograms > 0.0 &&
                                   state.bolideLedger.totalCoreAccretedMassKilograms() > 0.0,
                               "Seed 42 0->300 Myr records both prompt impact and tectonic/diapiric core segregation");
}

} // namespace

int runColumnMetallicCoreSegregationIntegrationTests() {
    int failures = 0;
    checkSubductionSegregatesSurfaceIronIntoCore(failures);
    checkSeedFortyTwoThreeHundredMillionYearNoIronSinkholes(failures);
    return failures;
}

} // namespace derivean::simulation::test
