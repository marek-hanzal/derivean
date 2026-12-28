#include "SimulationTestSupport.hpp"
#include "chronology/constant/JulianTime.hpp"
#include "column-tectonics/constant/ColumnTectonicsConstants.hpp"
#include "column-tectonics/fn/ComputeSlabPullLoadInternal.hpp"
#include "column-tectonics/fn/EvaluateEdgeSubductionSink.hpp"
#include "column-tectonics/fn/SpreadLowerCrust.hpp"
#include "column-thermal/fn/EvolveColumnThermal.hpp"
#include "planet-columns/CrustalSpreadingAndPassiveMarginTestHelpers.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/ColumnIsostasy.hpp"
#include "planet-columns/fn/CompactColumnGridGeometry.hpp"
#include "planet-columns/fn/PlanetColumnBalance.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <vector>

namespace derivean::simulation::test {
namespace {

using crustalSpreadingFixtures::assignCrustalColumnState;
using crustalSpreadingFixtures::initializeLevelThreeFixture;

void checkColdRidgePreservationAndHotPlateauCollapse(int& failures) {
    auto fixture = initializeLevelThreeFixture(failures, true, false, "L3 crustal-spreading fixture initializes");
    if (!fixture) {
        return;
    }
    auto& columns = *fixture;
    const auto& grid = *columns.grid;
    const double gravity = columns.parameters.surfaceGravityMetersPerSecondSquared;
    constexpr double felsicDensity = planetColumns::referenceFelsicDensityKilogramsPerCubicMeter;
    constexpr double mantleDensity = planetColumns::referenceMantleDensityKilogramsPerCubicMeter;
    const double felsicBuoyancyDensity = (mantleDensity - felsicDensity) * (felsicDensity / mantleDensity);
    const double felsicFactor = 0.5 * gravity * felsicBuoyancyDensity;

    for (std::uint32_t cellIndex = 0U; cellIndex < columns.columnCount(); ++cellIndex) {
        const auto& direction = grid.cellDirections[cellIndex];
        if (std::abs(direction.coordinateY) < 0.14 && direction.coordinateX > 0.0) {
            assignCrustalColumnState(columns, cellIndex, 1600.0, 130'000.0, 6'000.0, 34'000.0, 80'000.0);
        } else if (std::abs(direction.coordinateY) < 0.42 && direction.coordinateX > -0.2) {
            assignCrustalColumnState(columns, cellIndex, 1600.0, 120'000.0, 6'000.0, 26'000.0, 60'000.0);
        } else {
            assignCrustalColumnState(columns, cellIndex, 1600.0, 80'000.0, 7'000.0, 0.0, 0.0);
        }
    }
    planetColumns::computeColumnIsostasy(columns);

    columnTectonics::LowerCrustalSpreadingWorkspace spreadingWorkspace{};
    columnTectonics::computeLowerCrustalSpreadingEdgeTransfers(columns, 50.0e6 * chronology::secondsPerJulianYear,
                                                               spreadingWorkspace, nullptr);
    double maximumColdSpreadKilograms = 0.0;
    for (const double signedMass : spreadingWorkspace.edgeSignedSpreadMassKilograms) {
        maximumColdSpreadKilograms = std::max(maximumColdSpreadKilograms, std::abs(signedMass));
    }
    requireSimulationCondition(
        failures,
        columnTectonics::continentalDenudationDiffusivitySquareMetersPerSecond == 0.0 &&
            maximumColdSpreadKilograms == 0.0,
        "Zero blanket isotropic crustal diffusion preserves cold 32-40 km platforms and sharp linear ridges");

    const double pureFelsicViscosity = columnTectonics::computeLowerCrustFelsicViscosityPascalSeconds(1350.0, 1.3e9);
    const double maficCompositeViscosity =
        columnTectonics::computeLowerCrustCompositeViscosityPascalSeconds(1350.0, 1.3e9, 20'000.0, 25'000.0);
    requireSimulationCondition(failures, maficCompositeViscosity > 8.0 * pureFelsicViscosity,
                               "Composite mafic-felsic lower-crustal viscosity stiffens underplated Archean crust");

    assignCrustalColumnState(columns, 0U, 1650.0, 75'000.0, 6'000.0, 58'000.0, 0.0);
    planetColumns::computeColumnIsostasy(columns);
    const auto plateauProperties = columnTectonics::computeColumnLowerCrustSpreadingProperties(
        columns, 0U, gravity, felsicBuoyancyDensity, felsicFactor);
    requireSimulationCondition(failures,
                               plateauProperties.denudationDiffusivitySquareMetersPerSecond == 0.0 &&
                                   plateauProperties.lowerCrustDiffusivitySquareMetersPerSecond > 0.0 &&
                                   plateauProperties.lowerCrustExcessMeters > 5'000.0,
                               "Hot overthickened > 60 km plateau activates Bird ductile lower-crustal collapse");
}

void checkPassiveMarginStabilityAgainstRingSubduction(int& failures) {
    auto fixture = initializeLevelThreeFixture(failures, true, false, "L3 passive-margin fixture initializes");
    if (!fixture) {
        return;
    }
    auto& columns = *fixture;
    const auto& grid = *columns.grid;
    const auto compactGeometry = planetColumns::acquireCompactColumnGridGeometry(grid);
    const double gravity = columns.parameters.surfaceGravityMetersPerSecondSquared;
    const double slabLength = columnTectonics::referenceSubductedSlabLengthMeters;

    for (std::uint32_t cellIndex = 0U; cellIndex < columns.columnCount(); ++cellIndex) {
        const bool isBuoyantCrust = grid.cellDirections[cellIndex].coordinateX > 0.55;
        assignCrustalColumnState(columns, cellIndex, 1600.0, isBuoyantCrust ? 140'000.0 : 95'000.0, 7'000.0,
                                 isBuoyantCrust ? 34'000.0 : 0.0, isBuoyantCrust ? 90'000.0 : 0.0);
        columns.brittleDamage[cellIndex] = 0.0;
        columns.slabPullLoadKilogramsPerSquareMeter[cellIndex] = isBuoyantCrust ? 0.0 : 2.5e6;
    }
    planetColumns::computeColumnIsostasy(columns);

    const auto marginPair = crustalSpreadingFixtures::findDistinctMarginEdges(columns);
    requireSimulationCondition(failures, marginPair.found, "Found distinct passive and active margin edges");
    if (!marginPair.found) {
        return;
    }
    const std::uint32_t passiveDenseCell = marginPair.passiveDenseCell;
    const std::uint32_t activeDenseCell = marginPair.activeDenseCell;
    const std::size_t passiveEdgeIndex = marginPair.passiveEdgeIndex;
    const std::size_t activeEdgeIndex = marginPair.activeEdgeIndex;

    const auto& passiveEdge = grid.edges[passiveEdgeIndex];
    const auto& passiveTangent = (passiveEdge.firstCellIndex == passiveDenseCell)
                                     ? passiveEdge.outwardTangentFromFirst
                                     : passiveEdge.outwardTangentFromSecond;
    const double mantleSpeed = 0.05 / chronology::secondsPerJulianYear;
    columns.mantleVelocityEastMetersPerSecond[passiveDenseCell] =
        mantleSpeed * core::computeDotProduct(passiveTangent, grid.cellEastTangents[passiveDenseCell]);
    columns.mantleVelocityNorthMetersPerSecond[passiveDenseCell] =
        mantleSpeed * core::computeDotProduct(passiveTangent, grid.cellNorthTangents[passiveDenseCell]);

    std::vector<double> edgeYield(columns.edgeCount(), 0.0);
    std::vector<core::Vector3Double> plateVelocities(columns.columnCount(), core::Vector3Double{});
    const auto passiveForces = columnTectonics::detail::accumulateCellSlabDrivingForces(
        columns, *compactGeometry, passiveDenseCell, gravity, slabLength, edgeYield, plateVelocities);
    const auto passiveSink =
        columnTectonics::detail::evaluateEdgeOneSidedSubductionSink(columns, passiveEdgeIndex,
                                                                    {.firstCellIndex = passiveEdge.firstCellIndex,
                                                                     .secondCellIndex = passiveEdge.secondCellIndex,
                                                                     .edgeLengthMeters = passiveEdge.edgeLengthMeters},
                                                                    1.0e6 * chronology::secondsPerJulianYear);
    requireSimulationCondition(failures,
                               core::computeVectorLength(passiveForces.subductingPullForce) == 0.0 &&
                                   passiveSink.rawSubductedBasaltMassKilograms == 0.0,
                               "Intact passive margin resists spontaneous ring subduction under mantle downwelling");

    const auto& activeEdge = grid.edges[activeEdgeIndex];
    const std::uint32_t overridingCell =
        (activeEdge.firstCellIndex == activeDenseCell) ? activeEdge.secondCellIndex : activeEdge.firstCellIndex;
    const auto& activeTangent = (activeEdge.firstCellIndex == activeDenseCell) ? activeEdge.outwardTangentFromFirst
                                                                               : activeEdge.outwardTangentFromSecond;
    const double plateSpeed = 0.04 / chronology::secondsPerJulianYear;
    columns.brittleDamage[activeDenseCell] = 0.65;
    columns.brittleDamage[overridingCell] = 0.65;
    edgeYield[activeEdgeIndex] = 0.85;
    plateVelocities[activeDenseCell] = core::scaleVector(activeTangent, plateSpeed);

    const auto activeForces = columnTectonics::detail::accumulateCellSlabDrivingForces(
        columns, *compactGeometry, activeDenseCell, gravity, slabLength, edgeYield, plateVelocities);
    const auto activeSink = columnTectonics::detail::evaluateEdgeOneSidedSubductionSink(
        columns, activeEdgeIndex,
        {.firstCellIndex = activeEdge.firstCellIndex,
         .secondCellIndex = activeEdge.secondCellIndex,
         .sweptAreaSquareMeters = plateSpeed * activeEdge.edgeLengthMeters * chronology::secondsPerJulianYear * 1.0e6,
         .edgeLengthMeters = activeEdge.edgeLengthMeters,
         .rawNormalVelocityMetersPerSecond = (activeEdge.firstCellIndex == activeDenseCell) ? plateSpeed : -plateSpeed,
         .convergenceVelocityMetersPerSecond = plateSpeed,
         .yieldFraction = 0.85},
        1.0e6 * chronology::secondsPerJulianYear);
    requireSimulationCondition(failures,
                               core::computeVectorLength(activeForces.subductingPullForce) > 1.0e16 &&
                                   activeSink.rawSubductedBasaltMassKilograms > 1.0e14,
                               "Localized actively converging margin initiates one-sided slab pull and basalt sink");
}

void checkGlobalDepletedMantleRadiogenicBalanceAndParity(int& failures) {
    auto fixture = initializeLevelThreeFixture(failures, false, true, "L3 radiogenic-balance fixture initializes");
    if (!fixture) {
        return;
    }
    auto& baseState = *fixture;
    const auto& grid = *baseState.grid;
    for (std::uint32_t cellIndex = 0U; cellIndex < baseState.columnCount(); ++cellIndex) {
        const bool isBuoyantCrust = grid.cellDirections[cellIndex].coordinateY > 0.0;
        assignCrustalColumnState(baseState, cellIndex, 1600.0, isBuoyantCrust ? 140'000.0 : 80'000.0, 7'000.0,
                                 isBuoyantCrust ? 35'000.0 : 0.0, isBuoyantCrust ? 90'000.0 : 0.0);
    }
    planetColumns::computeColumnIsostasy(baseState);
    const auto initialBalance = planetColumns::computePlanetColumnBalance(baseState);

    auto serialState = baseState;
    auto parallelState = baseState;
    core::WorkQueue workQueue(4U);
    const double stepSeconds = 10.0e6 * chronology::secondsPerJulianYear;
    const time::PhysicalInterval interval{
        .beginSeconds = time::ExactSeconds{0},
        .durationSeconds = time::ExactSeconds{static_cast<std::int64_t>(stepSeconds)},
    };
    const auto serialResult = columnThermal::evolveColumnThermal(serialState, interval, {}, nullptr);
    const auto parallelResult = columnThermal::evolveColumnThermal(parallelState, interval, {}, &workQueue);
    requireSimulationCondition(failures, serialResult.has_value() && parallelResult.has_value(),
                               "Depleted-mantle radiogenic thermal evolution succeeds on 1T and 4T");
    if (!serialResult || !parallelResult) {
        return;
    }

    const bool bitwiseMatch =
        std::memcmp(serialState.mantleInternalEnergyJoules.data(), parallelState.mantleInternalEnergyJoules.data(),
                    serialState.columnCount() * sizeof(double)) == 0 &&
        std::memcmp(serialState.mantleTemperatureKelvin.data(), parallelState.mantleTemperatureKelvin.data(),
                    serialState.columnCount() * sizeof(double)) == 0;
    double thickSum = 0.0;
    double thickSolidAngle = 0.0;
    double thinSum = 0.0;
    double thinSolidAngle = 0.0;
    for (std::uint32_t cellIndex = 0U; cellIndex < serialState.columnCount(); ++cellIndex) {
        const double solidAngle = grid.cellSolidAnglesSteradians[cellIndex];
        if (serialState.felsicThicknessMeters[cellIndex] > 15'000.0) {
            thickSum += solidAngle * serialState.mantleTemperatureKelvin[cellIndex];
            thickSolidAngle += solidAngle;
        } else {
            thinSum += solidAngle * serialState.mantleTemperatureKelvin[cellIndex];
            thinSolidAngle += solidAngle;
        }
    }
    planetColumns::PlanetColumnBalance finalBalance{};
    const auto balanceVerification = planetColumns::verifyPlanetColumnStepFromBalance(
        initialBalance, serialState, &workQueue, &finalBalance, stepSeconds);
    requireSimulationCondition(
        failures,
        bitwiseMatch && balanceVerification.has_value() &&
            ((thickSum / thickSolidAngle) - (thinSum / thinSolidAngle)) > 0.0,
        "Global depleted-mantle radiogenic mass balance warms thick-lid mantle relative to thin-lid mantle, closes "
        "total energy, and preserves 1T == 4T bitwise parity");
}

} // namespace

int runCrustalSpreadingAndPassiveMarginCoreTests() {
    int failures = 0;
    checkColdRidgePreservationAndHotPlateauCollapse(failures);
    checkPassiveMarginStabilityAgainstRingSubduction(failures);
    checkGlobalDepletedMantleRadiogenicBalanceAndParity(failures);
    return failures;
}

} // namespace derivean::simulation::test
