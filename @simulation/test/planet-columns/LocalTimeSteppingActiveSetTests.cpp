// Cohesive core verification suite for Issue #876 active-set local time-stepping across crustal advection (16-layer
// stratigraphy), mantle horizontal advection, and aeolian explicit diffusion (366 lines; < 1e-14 conservation, 1T == 4T
// parity, Killing invariance across halo seams, and automatic > 80% dense fallback).
#include "planet-columns/LocalTimeSteppingTestHelpers.hpp"

#include "chronology/constant/JulianTime.hpp"
#include "column-aeolian/fn/EvolveColumnAeolian.hpp"
#include "column-atmosphere/fn/AtmosphericRadiativeTransfer.hpp"
#include "column-mantle/fn/EvolveColumnMantle.hpp"
#include "column-mantle/fn/MantleEnergyTransportSteps.hpp"
#include "column-mantle/fn/TransportMantleEnergy.hpp"
#include "column-tectonics/fn/AdvectCrustalColumns.hpp"
#include "planet-columns/SeedPlanetColumnStratigraphyTestHelper.hpp"
#include "planet-columns/fn/ColumnIsostasy.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "planet-columns/fn/PlanetColumnBalance.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <vector>

namespace derivean::simulation::test {
namespace {

using namespace localTimeSteppingSupport;

void checkCrustalAdvectionActiveSetConservationAndDeterminism(int& failures, core::WorkQueue& workQueue) {
    auto fixtureResult = buildStratifiedTectonicFixture(4U, 16U);
    requireSimulationCondition(failures, fixtureResult.has_value(),
                               "L4 16-layer crustal advection LTS fixture initializes");
    if (!fixtureResult) {
        return;
    }

    auto serialColumns = *fixtureResult;
    auto parallelColumns = *fixtureResult;
    const auto beforeBalance = planetColumns::computePlanetColumnBalance(serialColumns);

    std::vector<double> edgeNormalVelocity{};
    const double peakSpeed = 0.22 / chronology::secondsPerJulianYear;
    const double backgroundSpeed = 0.004 / chronology::secondsPerJulianYear;
    buildLocalizedHighCourantEdgeVelocityField(serialColumns, peakSpeed, backgroundSpeed, 0.14, edgeNormalVelocity);

    const double durationSeconds = 4.0e6 * chronology::secondsPerJulianYear;
    columnTectonics::CrustalAdvectionWorkspace serialWorkspace{};
    columnTectonics::CrustalAdvectionWorkspace parallelWorkspace{};
    columnTectonics::ColumnTectonicsStepSummary serialSummary{};
    columnTectonics::ColumnTectonicsStepSummary parallelSummary{};

    columnTectonics::advectAndDifferentiateCrustalColumnsWithWorkspace(
        serialColumns, edgeNormalVelocity, durationSeconds, 12U, serialSummary, serialWorkspace, nullptr);
    columnTectonics::advectAndDifferentiateCrustalColumnsWithWorkspace(
        parallelColumns, edgeNormalVelocity, durationSeconds, 12U, parallelSummary, parallelWorkspace, &workQueue);

    const auto afterBalance = planetColumns::computePlanetColumnBalance(serialColumns);
    const auto verifiedStep = planetColumns::verifyPlanetColumnStep(*fixtureResult, serialColumns);
    const double activeFraction = static_cast<double>(serialWorkspace.lastActiveAndHaloCellCount) /
                                  static_cast<double>(serialColumns.columnCount());
    if (currentTest.verbose) {
        std::printf(
            "  [LTS Crustal L4 16-layer] active=%u/%u (%.1f%%) activeEdges=%u massDrift=%.3e energyDrift=%.3e\n",
            serialWorkspace.lastActiveAndHaloCellCount, serialColumns.columnCount(), 100.0 * activeFraction,
            serialWorkspace.lastActiveEdgeCount,
            computeRelativeDrift(beforeBalance.totalMassKilograms, afterBalance.totalMassKilograms),
            computeRelativeDrift(beforeBalance.totalEnergyJoules, afterBalance.totalEnergyJoules));
    }

    requireSimulationCondition(
        failures,
        serialWorkspace.lastStepUsedActiveSetLocalTimeStepping && activeFraction > 0.01 && activeFraction < 0.55 &&
            serialWorkspace.lastActiveAndHaloCellCount == parallelWorkspace.lastActiveAndHaloCellCount &&
            serialWorkspace.lastActiveEdgeCount == parallelWorkspace.lastActiveEdgeCount && verifiedStep.has_value(),
        "Crustal advection LTS classifies localized fine+halo band cleanly and passes verifyPlanetColumnStep");
    verifyConservationWithinTolerance(failures,
                                      "Crustal advection LTS preserves mass, volatiles, and energy within 1e-14",
                                      beforeBalance, afterBalance, 1.0e-14);
    requireSimulationCondition(failures, arePlanetColumnsBitEqual(serialColumns, parallelColumns),
                               "Crustal advection LTS with 16-layer stratigraphy is bit-exact 1T == 4T");

    // Verify automatic dense fallback when > 80% of cells exceed coarse CFL.
    auto denseSerial = *fixtureResult;
    auto denseParallel = *fixtureResult;
    std::vector<double> globalFastVelocity{};
    buildLocalizedHighCourantEdgeVelocityField(denseSerial, 0.0, 0.25 / chronology::secondsPerJulianYear, 0.10,
                                               globalFastVelocity);
    columnTectonics::CrustalAdvectionWorkspace denseWorkspace{};
    columnTectonics::CrustalAdvectionWorkspace denseParallelWorkspace{};
    columnTectonics::ColumnTectonicsStepSummary denseSummary{};
    columnTectonics::ColumnTectonicsStepSummary denseParallelSummary{};
    columnTectonics::advectAndDifferentiateCrustalColumnsWithWorkspace(denseSerial, globalFastVelocity, durationSeconds,
                                                                       12U, denseSummary, denseWorkspace, nullptr);
    columnTectonics::advectAndDifferentiateCrustalColumnsWithWorkspace(denseParallel, globalFastVelocity,
                                                                       durationSeconds, 12U, denseParallelSummary,
                                                                       denseParallelWorkspace, &workQueue);
    const auto denseAfterBalance = planetColumns::computePlanetColumnBalance(denseSerial);
    requireSimulationCondition(
        failures,
        !denseWorkspace.lastStepUsedActiveSetLocalTimeStepping && arePlanetColumnsBitEqual(denseSerial, denseParallel),
        "Crustal advection automatically falls back to dense path above 80% active with 1T == 4T");
    verifyConservationWithinTolerance(failures,
                                      "Crustal advection dense fallback conserves mass and energy within 1e-14",
                                      beforeBalance, denseAfterBalance, 1.0e-14);
}

void checkCrustalAdvectionHaloKillingInvariance(int& failures) {
    planetColumns::PlanetParameters parameters{};
    parameters.seed = 7U;
    parameters.subdivisionLevel = 4U;
    parameters.enableAtmosphere = false;
    parameters.enableBiosphere = false;
    auto initialized = planetEvolution::initializePlanetColumns(parameters);
    requireSimulationCondition(failures, initialized.has_value(), "L4 Killing-halo LTS fixture initializes");
    if (!initialized) {
        return;
    }
    auto columns = *initialized;
    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        columns.surfaceTemperatureKelvin[cellIndex] = 280.0;
        columns.crustTemperatureKelvin[cellIndex] = 400.0;
        columns.mantleTemperatureKelvin[cellIndex] = 1'600.0;
        columns.surfaceLiquidFraction[cellIndex] = 0.0;
        columns.lithosphereThicknessMeters[cellIndex] = 75'000.0;
        columns.cratonicKeelThicknessMeters[cellIndex] = 0.0;
        columns.brittleDamage[cellIndex] = 0.25;
        const double area = std::max(grid.cellAreasSquareMeters[cellIndex], 1.0);
        const double basaltMass = 7'000.0 * planetColumns::referenceBasaltDensityKilogramsPerCubicMeter * area;
        columns.basaltMassKilograms[cellIndex] = basaltMass;
        columns.felsicMassKilograms[cellIndex] = 0.0;
        columns.surfaceIronMassKilograms[cellIndex] = 0.0;
        columns.crustInternalEnergyJoules[cellIndex] =
            basaltMass * planetColumns::crustSpecificEnthalpyJoulesPerKilogram(400.0, 0.0);
        columns.mantleInternalEnergyJoules[cellIndex] =
            columns.mantleMassKilograms[cellIndex] * planetColumns::mantleSpecificEnthalpyJoulesPerKilogram(1'600.0);
    }
    planetColumns::seedPlanetStratigraphyFromBulkScalars(columns);
    planetColumns::computeColumnIsostasy(columns);

    // Pure rigid-body rotation about Z: equatorial band exceeds coarse CFL (~40-65% active+halo) while polar caps
    // remain coarse, creating a clean divergence-free (div v == 0) fine/halo/coarse seam with zero spurious MORB gate.
    const double equatorSpeed = 0.05 / chronology::secondsPerJulianYear;
    const core::Vector3Double angularVelocity{0.0, 0.0, equatorSpeed};
    std::vector<double> edgeNormalVelocity(grid.edges.size(), 0.0);
    for (std::size_t edgeIndex = 0U; edgeIndex < grid.edges.size(); ++edgeIndex) {
        const auto& edge = grid.edges[edgeIndex];
        const auto firstVelocity = core::computeCrossProduct(angularVelocity, grid.cellDirections[edge.firstCellIndex]);
        const auto secondVelocity =
            core::computeCrossProduct(angularVelocity, grid.cellDirections[edge.secondCellIndex]);
        edgeNormalVelocity[edgeIndex] = 0.5 * (core::computeDotProduct(firstVelocity, edge.outwardTangentFromFirst) -
                                               core::computeDotProduct(secondVelocity, edge.outwardTangentFromSecond));
    }

    columnTectonics::CrustalAdvectionWorkspace workspace{};
    columnTectonics::ColumnTectonicsStepSummary summary{};
    const double durationSeconds = 3.0e6 * chronology::secondsPerJulianYear;
    columnTectonics::advectAndDifferentiateCrustalColumnsWithWorkspace(columns, edgeNormalVelocity, durationSeconds, 8U,
                                                                       summary, workspace, nullptr);
    double maximumLithosphereDriftMeters = 0.0;
    double maximumDamageDrift = 0.0;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        maximumLithosphereDriftMeters =
            std::max(maximumLithosphereDriftMeters, std::abs(columns.lithosphereThicknessMeters[cellIndex] - 75'000.0));
        maximumDamageDrift = std::max(maximumDamageDrift, std::abs(columns.brittleDamage[cellIndex] - 0.25));
    }
    if (currentTest.verbose) {
        std::printf("  [LTS Killing Seam L4] active=%u/%u (%.1f%%) ridgeBasalt=%.3e kg maxLithoDrift=%.3e m "
                    "maxDamageDrift=%.3e\n",
                    workspace.lastActiveAndHaloCellCount, cellCount,
                    100.0 * static_cast<double>(workspace.lastActiveAndHaloCellCount) / static_cast<double>(cellCount),
                    summary.ridgeBasaltEmplacedKilograms, maximumLithosphereDriftMeters, maximumDamageDrift);
    }
    requireSimulationCondition(failures,
                               workspace.lastStepUsedActiveSetLocalTimeStepping &&
                                   workspace.lastActiveAndHaloCellCount > 0U &&
                                   workspace.lastActiveAndHaloCellCount < (cellCount * 80U) / 100U &&
                                   summary.ridgeBasaltEmplacedKilograms == 0.0 && maximumLithosphereDriftMeters < 2.0 &&
                                   maximumDamageDrift < 1.0e-4,
                               "Rigid Killing rotation across fine/halo/coarse seam preserves exact zero ridge "
                               "emplacement and uniform lithosphere/damage without halo seam artifact");
}

void checkMantleAdvectionActiveSetConservationAndDeterminism(int& failures, core::WorkQueue& workQueue) {
    auto fixtureResult = buildStratifiedTectonicFixture(4U, 4U);
    requireSimulationCondition(failures, fixtureResult.has_value(), "L4 mantle advection LTS fixture initializes");
    if (!fixtureResult) {
        return;
    }
    auto serialColumns = *fixtureResult;
    const auto& grid = *serialColumns.grid;
    const std::uint32_t cellCount = serialColumns.columnCount();
    std::vector<core::Vector3Double> mantleVelocityVectors(cellCount);
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const auto& direction = grid.cellDirections[cellIndex];
        const double plumeWeight = std::exp(-((direction.coordinateX - 1.0) * (direction.coordinateX - 1.0) +
                                              direction.coordinateY * direction.coordinateY) /
                                            0.05);
        const double mantleTemperature = 1'580.0 + 220.0 * plumeWeight - 90.0 * std::max(0.0, -direction.coordinateX);
        serialColumns.mantleTemperatureKelvin[cellIndex] = mantleTemperature;
        serialColumns.mantleInternalEnergyJoules[cellIndex] =
            serialColumns.mantleMassKilograms[cellIndex] *
            planetColumns::mantleSpecificEnthalpyJoulesPerKilogram(mantleTemperature);
        const double speed = (0.005 + 0.35 * plumeWeight) / chronology::secondsPerJulianYear;
        const core::Vector3Double tangent{-direction.coordinateY, direction.coordinateX, 0.0};
        const double tangentLength = core::computeVectorLength(tangent);
        mantleVelocityVectors[cellIndex] =
            tangentLength > 1.0e-12 ? core::scaleVector(tangent, speed / tangentLength) : core::Vector3Double{};
    }
    auto parallelColumns = serialColumns;
    const auto beforeBalance = planetColumns::computePlanetColumnBalance(serialColumns);

    const double durationSeconds = 5.0e6 * chronology::secondsPerJulianYear;
    columnMantle::MantleTransportWorkspace probeWorkspace{};
    columnMantle::MantleAdvectionContext probeContext{};
    probeContext.upperChannelEnergyFraction = 0.35;
    probeContext.cellChunkSize = planetColumns::chooseDeterministicColumnChunkSize(cellCount);
    probeContext.edgeChunkSize = planetColumns::chooseDeterministicEdgeChunkSize(serialColumns.edgeCount());
    probeContext.cellChunkCount = planetColumns::computeDeterministicChunkCount(cellCount, probeContext.cellChunkSize);
    probeWorkspace.plateVelocityVectorsMetersPerSecond.assign(cellCount, core::Vector3Double{});
    columnMantle::detail::computeMantleAdvectionAndOverturningMassFluxes(
        serialColumns, mantleVelocityVectors, durationSeconds, probeContext, probeWorkspace, nullptr);

    columnMantle::ColumnMantleStepSummary serialSummary{};
    columnMantle::ColumnMantleStepSummary parallelSummary{};
    columnMantle::transportMantleThermalEnergy(serialColumns, mantleVelocityVectors, 2'885'000.0, 1'000'000.0, 1.0e-9,
                                               durationSeconds, serialSummary, nullptr);
    columnMantle::transportMantleThermalEnergy(parallelColumns, mantleVelocityVectors, 2'885'000.0, 1'000'000.0, 1.0e-9,
                                               durationSeconds, parallelSummary, &workQueue);

    const auto afterBalance = planetColumns::computePlanetColumnBalance(serialColumns);
    const double mantleEnergyDrift =
        computeRelativeDrift(beforeBalance.mantleInternalEnergyJoules, afterBalance.mantleInternalEnergyJoules);
    const double activeFraction =
        static_cast<double>(probeContext.activeAndHaloCellCount) / static_cast<double>(cellCount);
    if (currentTest.verbose) {
        std::printf("  [LTS Mantle L4] substeps=%u active=%u/%u (%.1f%%) mantleEnergyDrift=%.3e\n",
                    probeContext.substepCount, probeContext.activeAndHaloCellCount, cellCount, 100.0 * activeFraction,
                    mantleEnergyDrift);
    }
    requireSimulationCondition(
        failures,
        probeContext.substepCount >= 4U && probeContext.useActiveSetLocalTimeStepping && activeFraction > 0.01 &&
            activeFraction < 0.50 && mantleEnergyDrift <= 1.0e-14 &&
            serialColumns.mantleInternalEnergyJoules == parallelColumns.mantleInternalEnergyJoules &&
            serialColumns.mantleTemperatureKelvin == parallelColumns.mantleTemperatureKelvin,
        "Mantle horizontal advection LTS activates on localized plume, conserves energy < 1e-14, and is 1T == 4T");
}

void checkAeolianActiveSubaerialConservationAndDeterminism(int& failures, core::WorkQueue& workQueue) {
    planetColumns::PlanetParameters parameters{};
    parameters.seed = 42U;
    parameters.subdivisionLevel = 4U;
    parameters.totalMassKilograms = 1.5e22;
    parameters.presentSolarConstantWattsPerSquareMeter = 25'000.0;
    parameters.enableAtmosphere = true;
    parameters.enableBiosphere = false;
    parameters.enableBolideBombardment = false;
    auto initialized = planetEvolution::initializePlanetColumns(parameters);
    requireSimulationCondition(failures, initialized.has_value(), "L4 aeolian active-set fixture initializes");
    if (!initialized) {
        return;
    }
    auto serialColumns = *initialized;
    const auto& grid = *serialColumns.grid;
    const std::uint32_t cellCount = serialColumns.columnCount();
    const double radius = serialColumns.parameters.referenceRadiusMeters;
    const double gravity = serialColumns.parameters.surfaceGravityMetersPerSecondSquared;
    const double surfaceArea = 4.0 * 3.14159265358979323846 * radius * radius;
    serialColumns.atmosphere.atmosphericNitrogenMassKilograms = (1.01325e5 * surfaceArea) / gravity;
    serialColumns.atmosphere.atmosphericCarbonDioxideMassKilograms = 0.0;
    serialColumns.atmosphere.atmosphericWaterVaporMassKilograms = 0.0;
    serialColumns.atmosphere.atmosphericSilicateVaporMassKilograms = 0.0;
    serialColumns.atmosphere.condensedSurfaceWaterMassKilograms = 0.0;
    serialColumns.atmosphere.crustCarbonateCarbonDioxideMassKilograms = 0.0;

    std::uint32_t submergedCount = 0U;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const auto& direction = grid.cellDirections[cellIndex];
        const double cellArea = std::max(grid.cellAreasSquareMeters[cellIndex], 1.0);
        const bool isLand = direction.coordinateX > 0.45;
        serialColumns.surfaceTemperatureKelvin[cellIndex] = 300.0;
        serialColumns.crustTemperatureKelvin[cellIndex] = 340.0;
        serialColumns.surfaceLiquidFraction[cellIndex] = 0.0;
        serialColumns.lithosphereThicknessMeters[cellIndex] = 45'000.0;
        serialColumns.brittleDamage[cellIndex] = 0.95;
        const double basaltMeters = 3'000.0 + 1'500.0 * std::max(0.0, -direction.coordinateY);
        const double basaltMass = basaltMeters * planetColumns::referenceBasaltDensityKilogramsPerCubicMeter * cellArea;
        const double felsicMeters = isLand ? (10'000.0 + 8'000.0 * std::max(0.0, direction.coordinateX - 0.45)) : 0.0;
        const double felsicMass = felsicMeters * planetColumns::referenceFelsicDensityKilogramsPerCubicMeter * cellArea;
        serialColumns.basaltMassKilograms[cellIndex] = basaltMass;
        serialColumns.felsicMassKilograms[cellIndex] = felsicMass;
        serialColumns.surfaceIronMassKilograms[cellIndex] = 0.0;
        serialColumns.soilRegolithMassKilograms[cellIndex] = isLand ? (500.0 * cellArea) : 0.0;
        serialColumns.waterMassKilograms[cellIndex] =
            isLand ? 0.0 : (2'500.0 * planetColumns::referenceWaterDensityKilogramsPerCubicMeter * cellArea);
        serialColumns.surfaceIceMassKilograms[cellIndex] = 0.0;
        serialColumns.surfaceIceFraction[cellIndex] = 0.0;
        if (!isLand) {
            ++submergedCount;
        }
        const double crustMass = basaltMass + felsicMass;
        serialColumns.crustInternalEnergyJoules[cellIndex] =
            crustMass * planetColumns::crustSpecificEnthalpyJoulesPerKilogram(340.0, felsicMass / crustMass);
    }
    serialColumns.atmosphere.volatileAndAtmosphereInternalEnergyJoules =
        columnAtmosphere::computeVolatileReservoirTargetEnergyJoules(serialColumns.atmosphere, 300.0, 1'150.0);
    columnAtmosphere::refreshDerivedAtmosphereState(serialColumns.atmosphere, gravity, surfaceArea, 300.0);
    planetColumns::seedPlanetStratigraphyFromBulkScalars(serialColumns);
    planetColumns::computeColumnIsostasy(serialColumns);

    const auto beforeState = serialColumns;
    auto parallelColumns = serialColumns;
    const auto beforeBalance = planetColumns::computePlanetColumnBalance(serialColumns);
    const time::PhysicalInterval interval{
        .beginSeconds = time::ExactSeconds{0},
        .durationSeconds = time::ExactSeconds{static_cast<std::int64_t>(200.0e9 * chronology::secondsPerJulianYear)},
    };
    const auto serialResult = columnAeolian::evolveColumnAeolian(serialColumns, interval, {}, nullptr);
    const auto parallelResult = columnAeolian::evolveColumnAeolian(parallelColumns, interval, {}, &workQueue);
    const auto afterBalance = planetColumns::computePlanetColumnBalance(serialColumns);
    const auto verifiedStep = planetColumns::verifyPlanetColumnStep(beforeState, serialColumns);

    bool submergedUntouched = true;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        if (beforeState.waterMassKilograms[cellIndex] > 0.0 &&
            (serialColumns.basaltMassKilograms[cellIndex] != beforeState.basaltMassKilograms[cellIndex] ||
             serialColumns.felsicMassKilograms[cellIndex] != beforeState.felsicMassKilograms[cellIndex] ||
             serialColumns.crustInternalEnergyJoules[cellIndex] != beforeState.crustInternalEnergyJoules[cellIndex])) {
            submergedUntouched = false;
            break;
        }
    }
    if (currentTest.verbose) {
        std::printf("  [LTS Aeolian L4] substeps=%u submerged=%u/%u transported=%.3e kg verified=%d (%s) "
                    "submergedUntouched=%d bitEqual=%d\n",
                    serialResult ? serialResult->transportSubsteps : 0U, submergedCount, cellCount,
                    serialResult ? serialResult->transportedCrustMassKilograms : 0.0, verifiedStep.has_value() ? 1 : 0,
                    verifiedStep ? "ok" : verifiedStep.error().c_str(), submergedUntouched ? 1 : 0,
                    arePlanetColumnsBitEqual(serialColumns, parallelColumns) ? 1 : 0);
    }
    requireSimulationCondition(failures,
                               serialResult.has_value() && parallelResult.has_value() && verifiedStep.has_value() &&
                                   serialResult->transportSubsteps >= 2U &&
                                   serialResult->transportedCrustMassKilograms > 0.0 && submergedUntouched &&
                                   arePlanetColumnsBitEqual(serialColumns, parallelColumns),
                               "Aeolian active-subaerial subcycling leaves ocean cells untouched with 1T == 4T parity");
    verifyConservationWithinTolerance(failures, "Aeolian active-subaerial subcycling conserves mass/energy < 1e-14",
                                      beforeBalance, afterBalance, 1.0e-14);
}

} // namespace

int runLocalTimeSteppingActiveSetCoreTests() {
    int failures = 0;
    core::WorkQueue workQueue(4U);
    checkCrustalAdvectionActiveSetConservationAndDeterminism(failures, workQueue);
    checkCrustalAdvectionHaloKillingInvariance(failures);
    checkMantleAdvectionActiveSetConservationAndDeterminism(failures, workQueue);
    checkAeolianActiveSubaerialConservationAndDeterminism(failures, workQueue);
    return failures;
}

} // namespace derivean::simulation::test
