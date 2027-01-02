// Cohesive L6 (40,962 cells) integration and focused speedup verification suite for Issue #876 active-set local
// time-stepping across crustal advection, mantle advection, and aeolian explicit diffusion (310 lines).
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
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <vector>

namespace derivean::simulation::test {
namespace {

using namespace localTimeSteppingSupport;

[[nodiscard]] double elapsedMillisecondsSince(std::chrono::steady_clock::time_point startTime) noexcept {
    return std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - startTime).count();
}

void checkLargeGridCrustalAdvectionLocalTimeSteppingSpeedup(int& failures, core::WorkQueue& workQueue) {
    auto fixtureResult = buildStratifiedTectonicFixture(6U, 8U);
    requireSimulationCondition(failures, fixtureResult.has_value(), "L6 crustal advection LTS fixture initializes");
    if (!fixtureResult) {
        return;
    }

    const std::uint32_t cellCount = fixtureResult->columnCount();
    std::vector<double> localizedVelocity{};
    std::vector<double> globalDenseVelocity{};
    buildLocalizedHighCourantEdgeVelocityField(*fixtureResult, 0.14 / chronology::secondsPerJulianYear,
                                               0.001 / chronology::secondsPerJulianYear, 0.045, localizedVelocity);
    buildLocalizedHighCourantEdgeVelocityField(*fixtureResult, 0.0, 0.14 / chronology::secondsPerJulianYear, 0.045,
                                               globalDenseVelocity);

    const double durationSeconds = 2.0e6 * chronology::secondsPerJulianYear;
    constexpr std::uint32_t substeps = 16U;
    columnTectonics::CrustalAdvectionWorkspace localTimeStepWorkspace{};
    columnTectonics::CrustalAdvectionWorkspace denseWorkspace{};
    columnTectonics::ColumnTectonicsStepSummary summary{};

    // Warm up thread-local workspace allocations before timing.
    {
        auto warmupColumns = *fixtureResult;
        columnTectonics::advectAndDifferentiateCrustalColumnsWithWorkspace(
            warmupColumns, localizedVelocity, durationSeconds, substeps, summary, localTimeStepWorkspace, &workQueue);
    }

    auto localTimeStepParallel = *fixtureResult;
    auto localTimeStepSerial = *fixtureResult;
    auto denseParallel = *fixtureResult;
    const auto beforeBalance = planetColumns::computePlanetColumnBalance(localTimeStepParallel, &workQueue);

    const auto localTimeStepStart = std::chrono::steady_clock::now();
    columnTectonics::advectAndDifferentiateCrustalColumnsWithWorkspace(localTimeStepParallel, localizedVelocity,
                                                                       durationSeconds, substeps, summary,
                                                                       localTimeStepWorkspace, &workQueue);
    const double localTimeStepMilliseconds = elapsedMillisecondsSince(localTimeStepStart);

    const auto denseStart = std::chrono::steady_clock::now();
    columnTectonics::advectAndDifferentiateCrustalColumnsWithWorkspace(
        denseParallel, globalDenseVelocity, durationSeconds, substeps, summary, denseWorkspace, &workQueue);
    const double denseMilliseconds = elapsedMillisecondsSince(denseStart);

    columnTectonics::CrustalAdvectionWorkspace serialWorkspace{};
    columnTectonics::advectAndDifferentiateCrustalColumnsWithWorkspace(
        localTimeStepSerial, localizedVelocity, durationSeconds, substeps, summary, serialWorkspace, nullptr);

    const auto afterBalance = planetColumns::computePlanetColumnBalance(localTimeStepParallel, &workQueue);
    const double activePercent =
        100.0 * static_cast<double>(localTimeStepWorkspace.lastActiveAndHaloCellCount) / static_cast<double>(cellCount);
    const double speedup = denseMilliseconds / std::max(localTimeStepMilliseconds, 1.0e-3);
    std::printf("  [LTS Benchmark L6 Crustal 8-layer x%u substeps] active=%u/%u (%.1f%%) localTimeStep=%.2f ms "
                "dense=%.2f ms speedup=%.2fx\n",
                substeps, localTimeStepWorkspace.lastActiveAndHaloCellCount, cellCount, activePercent,
                localTimeStepMilliseconds, denseMilliseconds, speedup);

    requireSimulationCondition(failures,
                               localTimeStepWorkspace.lastStepUsedActiveSetLocalTimeStepping &&
                                   !denseWorkspace.lastStepUsedActiveSetLocalTimeStepping && activePercent < 15.0 &&
                                   arePlanetColumnsBitEqual(localTimeStepSerial, localTimeStepParallel),
                               "L6 crustal advection LTS achieves < 15% active set and bit-exact 1T == 4T parity");
    verifyConservationWithinTolerance(failures, "L6 crustal advection LTS conserves mass and energy within 1e-14",
                                      beforeBalance, afterBalance, 1.0e-14);
}

void checkLargeGridMantleAdvectionLocalTimeSteppingSpeedup(int& failures, core::WorkQueue& workQueue) {
    planetColumns::PlanetParameters parameters{};
    parameters.seed = 42U;
    parameters.subdivisionLevel = 6U;
    parameters.enableAtmosphere = false;
    parameters.enableBiosphere = false;
    auto fixtureResult = planetEvolution::initializePlanetColumns(parameters);
    requireSimulationCondition(failures, fixtureResult.has_value(), "L6 mantle advection LTS fixture initializes");
    if (!fixtureResult) {
        return;
    }

    const auto& grid = *fixtureResult->grid;
    const std::uint32_t cellCount = fixtureResult->columnCount();
    std::vector<core::Vector3Double> localizedVelocity(cellCount);
    std::vector<core::Vector3Double> denseVelocity(cellCount);
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const auto& direction = grid.cellDirections[cellIndex];
        const double plumeWeight = std::exp(-((direction.coordinateX - 1.0) * (direction.coordinateX - 1.0) +
                                              direction.coordinateY * direction.coordinateY) /
                                            0.012);
        const double mantleTemperature = 1'600.0 + 180.0 * plumeWeight;
        fixtureResult->mantleTemperatureKelvin[cellIndex] = mantleTemperature;
        fixtureResult->mantleInternalEnergyJoules[cellIndex] =
            fixtureResult->mantleMassKilograms[cellIndex] *
            planetColumns::mantleSpecificEnthalpyJoulesPerKilogram(mantleTemperature);
        const core::Vector3Double tangent{-direction.coordinateY, direction.coordinateX, 0.0};
        const double tangentLength = core::computeVectorLength(tangent);
        const double localSpeed = (0.002 + 0.30 * plumeWeight) / chronology::secondsPerJulianYear;
        const double globalSpeed = 0.30 / chronology::secondsPerJulianYear;
        if (tangentLength > 1.0e-12) {
            localizedVelocity[cellIndex] = core::scaleVector(tangent, localSpeed / tangentLength);
            denseVelocity[cellIndex] = core::scaleVector(tangent, globalSpeed / tangentLength);
        }
    }

    const double durationSeconds = 4.0e6 * chronology::secondsPerJulianYear;
    columnMantle::MantleTransportWorkspace probeWorkspace{};
    columnMantle::MantleAdvectionContext probeContext{};
    probeContext.upperChannelEnergyFraction = 0.35;
    probeContext.cellChunkSize = planetColumns::chooseDeterministicColumnChunkSize(cellCount);
    probeContext.edgeChunkSize = planetColumns::chooseDeterministicEdgeChunkSize(fixtureResult->edgeCount());
    probeContext.cellChunkCount = planetColumns::computeDeterministicChunkCount(cellCount, probeContext.cellChunkSize);
    probeWorkspace.plateVelocityVectorsMetersPerSecond.assign(cellCount, core::Vector3Double{});
    columnMantle::detail::computeMantleAdvectionAndOverturningMassFluxes(
        *fixtureResult, localizedVelocity, durationSeconds, probeContext, probeWorkspace, &workQueue);

    auto localTimeStepParallel = *fixtureResult;
    auto localTimeStepSerial = *fixtureResult;
    auto denseParallel = *fixtureResult;
    const auto beforeBalance = planetColumns::computePlanetColumnBalance(localTimeStepParallel, &workQueue);
    columnMantle::ColumnMantleStepSummary summary{};

    // Warm up workspace once before timing.
    {
        auto warmupColumns = *fixtureResult;
        columnMantle::transportMantleThermalEnergy(warmupColumns, localizedVelocity, 2'885'000.0, 1'000'000.0, 1.0e-9,
                                                   durationSeconds, summary, &workQueue);
    }

    const auto localTimeStepStart = std::chrono::steady_clock::now();
    columnMantle::transportMantleThermalEnergy(localTimeStepParallel, localizedVelocity, 2'885'000.0, 1'000'000.0,
                                               1.0e-9, durationSeconds, summary, &workQueue);
    const double localTimeStepMilliseconds = elapsedMillisecondsSince(localTimeStepStart);

    const auto denseStart = std::chrono::steady_clock::now();
    columnMantle::transportMantleThermalEnergy(denseParallel, denseVelocity, 2'885'000.0, 1'000'000.0, 1.0e-9,
                                               durationSeconds, summary, &workQueue);
    const double denseMilliseconds = elapsedMillisecondsSince(denseStart);

    columnMantle::transportMantleThermalEnergy(localTimeStepSerial, localizedVelocity, 2'885'000.0, 1'000'000.0, 1.0e-9,
                                               durationSeconds, summary, nullptr);

    const auto afterBalance = planetColumns::computePlanetColumnBalance(localTimeStepParallel, &workQueue);
    const double activePercent =
        100.0 * static_cast<double>(probeContext.activeAndHaloCellCount) / static_cast<double>(cellCount);
    const double speedup = denseMilliseconds / std::max(localTimeStepMilliseconds, 1.0e-3);
    std::printf("  [LTS Benchmark L6 Mantle x%u substeps] active=%u/%u (%.1f%%) localTimeStep=%.2f ms dense=%.2f ms "
                "speedup=%.2fx\n",
                probeContext.substepCount, probeContext.activeAndHaloCellCount, cellCount, activePercent,
                localTimeStepMilliseconds, denseMilliseconds, speedup);

    requireSimulationCondition(
        failures,
        probeContext.useActiveSetLocalTimeStepping && activePercent < 15.0 &&
            computeRelativeDrift(beforeBalance.mantleInternalEnergyJoules, afterBalance.mantleInternalEnergyJoules) <=
                1.0e-14 &&
            localTimeStepSerial.mantleInternalEnergyJoules == localTimeStepParallel.mantleInternalEnergyJoules,
        "L6 mantle advection LTS achieves < 15% active set, < 1e-14 energy conservation, and 1T == 4T parity");
}

void checkLargeGridAeolianActiveSubaerialSpeedup(int& failures, core::WorkQueue& workQueue) {
    planetColumns::PlanetParameters parameters{};
    parameters.seed = 42U;
    parameters.subdivisionLevel = 6U;
    parameters.totalMassKilograms = 1.5e22;
    parameters.presentSolarConstantWattsPerSquareMeter = 25'000.0;
    parameters.enableAtmosphere = true;
    parameters.enableBiosphere = false;
    parameters.enableBolideBombardment = false;
    auto oceanContinentFixture = planetEvolution::initializePlanetColumns(parameters);
    requireSimulationCondition(failures, oceanContinentFixture.has_value(), "L6 aeolian LTS fixture initializes");
    if (!oceanContinentFixture) {
        return;
    }

    const auto& grid = *oceanContinentFixture->grid;
    const std::uint32_t cellCount = oceanContinentFixture->columnCount();
    const double radius = oceanContinentFixture->parameters.referenceRadiusMeters;
    const double gravity = oceanContinentFixture->parameters.surfaceGravityMetersPerSecondSquared;
    const double surfaceArea = 4.0 * 3.14159265358979323846 * radius * radius;
    oceanContinentFixture->atmosphere.atmosphericNitrogenMassKilograms = (1.01325e5 * surfaceArea) / gravity;
    oceanContinentFixture->atmosphere.atmosphericCarbonDioxideMassKilograms = 0.0;
    oceanContinentFixture->atmosphere.atmosphericWaterVaporMassKilograms = 0.0;
    oceanContinentFixture->atmosphere.atmosphericSilicateVaporMassKilograms = 0.0;
    oceanContinentFixture->atmosphere.condensedSurfaceWaterMassKilograms = 0.0;
    oceanContinentFixture->atmosphere.crustCarbonateCarbonDioxideMassKilograms = 0.0;

    std::uint32_t landCellCount = 0U;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const auto& direction = grid.cellDirections[cellIndex];
        const double cellArea = std::max(grid.cellAreasSquareMeters[cellIndex], 1.0);
        const bool isLand = direction.coordinateX > 0.45;
        if (isLand) {
            ++landCellCount;
        }
        oceanContinentFixture->surfaceTemperatureKelvin[cellIndex] = 300.0;
        oceanContinentFixture->crustTemperatureKelvin[cellIndex] = 340.0;
        oceanContinentFixture->surfaceLiquidFraction[cellIndex] = 0.0;
        oceanContinentFixture->lithosphereThicknessMeters[cellIndex] = 45'000.0;
        oceanContinentFixture->brittleDamage[cellIndex] = 0.95;
        const double basaltMeters = 3'000.0 + 1'500.0 * std::max(0.0, -direction.coordinateY);
        const double basaltMass = basaltMeters * planetColumns::referenceBasaltDensityKilogramsPerCubicMeter * cellArea;
        const double felsicMeters = isLand ? (10'000.0 + 8'000.0 * std::max(0.0, direction.coordinateX - 0.45)) : 0.0;
        const double felsicMass = felsicMeters * planetColumns::referenceFelsicDensityKilogramsPerCubicMeter * cellArea;
        oceanContinentFixture->basaltMassKilograms[cellIndex] = basaltMass;
        oceanContinentFixture->felsicMassKilograms[cellIndex] = felsicMass;
        oceanContinentFixture->surfaceIronMassKilograms[cellIndex] = 0.0;
        oceanContinentFixture->waterMassKilograms[cellIndex] =
            isLand ? 0.0 : (2'500.0 * planetColumns::referenceWaterDensityKilogramsPerCubicMeter * cellArea);
        oceanContinentFixture->surfaceIceMassKilograms[cellIndex] = 0.0;
        oceanContinentFixture->surfaceIceFraction[cellIndex] = 0.0;
        const double crustMass = basaltMass + felsicMass;
        oceanContinentFixture->crustInternalEnergyJoules[cellIndex] =
            crustMass * planetColumns::crustSpecificEnthalpyJoulesPerKilogram(340.0, felsicMass / crustMass);
    }
    oceanContinentFixture->atmosphere.volatileAndAtmosphereInternalEnergyJoules =
        columnAtmosphere::computeVolatileReservoirTargetEnergyJoules(oceanContinentFixture->atmosphere, 300.0, 1'150.0);
    columnAtmosphere::refreshDerivedAtmosphereState(oceanContinentFixture->atmosphere, gravity, surfaceArea, 300.0);
    planetColumns::seedPlanetStratigraphyFromBulkScalars(*oceanContinentFixture);
    planetColumns::computeColumnIsostasy(*oceanContinentFixture);

    auto dryDenseFixture = *oceanContinentFixture;
    std::fill(dryDenseFixture.waterMassKilograms.begin(), dryDenseFixture.waterMassKilograms.end(), 0.0);
    planetColumns::computeColumnIsostasy(dryDenseFixture);

    const time::PhysicalInterval interval{
        .beginSeconds = time::ExactSeconds{0},
        .durationSeconds = time::ExactSeconds{static_cast<std::int64_t>(200.0e9 * chronology::secondsPerJulianYear)},
    };
    auto oceanParallel = *oceanContinentFixture;
    auto oceanSerial = *oceanContinentFixture;
    const auto beforeBalance = planetColumns::computePlanetColumnBalance(oceanParallel, &workQueue);

    // Warm up workspace allocations before timing.
    {
        auto warmupColumns = *oceanContinentFixture;
        const auto warmupResult = columnAeolian::evolveColumnAeolian(warmupColumns, interval, {}, &workQueue);
        requireSimulationCondition(failures, warmupResult.has_value(), "L6 aeolian active-set warmup step succeeds");
    }

    const auto oceanStart = std::chrono::steady_clock::now();
    const auto oceanResult = columnAeolian::evolveColumnAeolian(oceanParallel, interval, {}, &workQueue);
    const double oceanMilliseconds = elapsedMillisecondsSince(oceanStart);

    const auto dryStart = std::chrono::steady_clock::now();
    const auto dryResult = columnAeolian::evolveColumnAeolian(dryDenseFixture, interval, {}, &workQueue);
    const double dryMilliseconds = elapsedMillisecondsSince(dryStart);

    const auto serialResult = columnAeolian::evolveColumnAeolian(oceanSerial, interval, {}, nullptr);
    const auto afterBalance = planetColumns::computePlanetColumnBalance(oceanParallel, &workQueue);
    const double landPercent = 100.0 * static_cast<double>(landCellCount) / static_cast<double>(cellCount);
    const double speedup = dryMilliseconds / std::max(oceanMilliseconds, 1.0e-3);
    std::printf("  [LTS Benchmark L6 Aeolian x%u/dry=%u substeps] land=%u/%u (%.1f%%) D=%.3e activeSet=%.2f ms "
                "dryDense=%.2f ms speedup=%.2fx\n",
                oceanResult ? oceanResult->transportSubsteps : 0U, dryResult ? dryResult->transportSubsteps : 0U,
                landCellCount, cellCount, landPercent,
                oceanResult ? oceanResult->macroTopographicDiffusivitySquareMetersPerSecond : 0.0, oceanMilliseconds,
                dryMilliseconds, speedup);

    requireSimulationCondition(failures,
                               oceanResult.has_value() && dryResult.has_value() && serialResult.has_value() &&
                                   oceanResult->transportSubsteps >= 2U &&
                                   arePlanetColumnsBitEqual(oceanSerial, oceanParallel),
                               "L6 aeolian active-subaerial subcycling achieves 1T == 4T parity across multi-substeps");
    verifyConservationWithinTolerance(failures, "L6 aeolian active-subaerial conserves mass and energy within 1e-14",
                                      beforeBalance, afterBalance, 1.0e-14);
}

} // namespace

int runLocalTimeSteppingActiveSetIntegrationTests() {
    int failures = 0;
    core::WorkQueue workQueue(4U);
    checkLargeGridCrustalAdvectionLocalTimeSteppingSpeedup(failures, workQueue);
    checkLargeGridMantleAdvectionLocalTimeSteppingSpeedup(failures, workQueue);
    checkLargeGridAeolianActiveSubaerialSpeedup(failures, workQueue);
    return failures;
}

} // namespace derivean::simulation::test
