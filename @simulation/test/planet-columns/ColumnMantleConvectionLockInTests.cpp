#include "SimulationTestSupport.hpp"

#include "chronology/constant/JulianTime.hpp"
#include "column-mantle/constant/ColumnMantleConstants.hpp"
#include "column-mantle/fn/EvolveColumnMantle.hpp"
#include "planet-columns/SeedPlanetColumnStratigraphyTestHelper.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/ColumnEnthalpy.hpp"
#include "planet-columns/fn/ColumnIsostasy.hpp"
#include "planet-columns/fn/PlanetColumnBalance.hpp"
#include "planet-columns/fn/SyncPlanetColumnStratigraphy.hpp"
#include "planet-evolution/fn/InitializePlanetEvolution.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>

namespace derivean::simulation::test {
namespace {

[[nodiscard]] double computeZonalLegendreMode(std::uint32_t harmonicDegree, double cosineLatitude) noexcept {
    if (harmonicDegree == 0U) {
        return 1.0;
    }
    double previousValue = 1.0;
    double currentValue = cosineLatitude;
    for (std::uint32_t degree = 2U; degree <= harmonicDegree; ++degree) {
        const double degreeValue = static_cast<double>(degree);
        const double nextValue =
            ((2.0 * degreeValue - 1.0) * cosineLatitude * currentValue - (degreeValue - 1.0) * previousValue) /
            degreeValue;
        previousValue = currentValue;
        currentValue = nextValue;
    }
    return currentValue;
}

void assignMantleLockInColumn(planetColumns::PlanetColumns& columns, std::uint32_t columnIndex,
                              double mantleTemperatureKelvin, double felsicThicknessMeters) {
    const double areaSquareMeters = columns.grid->cellAreasSquareMeters[columnIndex];
    const double basaltMass = 7'000.0 * planetColumns::referenceBasaltDensityKilogramsPerCubicMeter * areaSquareMeters;
    const double felsicMass =
        felsicThicknessMeters * planetColumns::referenceFelsicDensityKilogramsPerCubicMeter * areaSquareMeters;
    columns.surfaceTemperatureKelvin[columnIndex] = 285.0;
    columns.crustTemperatureKelvin[columnIndex] = 285.0;
    columns.mantleTemperatureKelvin[columnIndex] = mantleTemperatureKelvin;
    columns.surfaceLiquidFraction[columnIndex] = 0.0;
    columns.lithosphereThicknessMeters[columnIndex] = felsicThicknessMeters > 0.0 ? 140'000.0 : 75'000.0;
    columns.basaltThicknessMeters[columnIndex] = 7'000.0;
    columns.felsicThicknessMeters[columnIndex] = felsicThicknessMeters;
    columns.cratonicKeelThicknessMeters[columnIndex] = felsicThicknessMeters > 0.0 ? 90'000.0 : 0.0;
    columns.basaltMassKilograms[columnIndex] = basaltMass;
    columns.felsicMassKilograms[columnIndex] = felsicMass;
    columns.surfaceIronMassKilograms[columnIndex] = 0.0;
    planetColumns::seedColumnStratigraphyFromBulkScalars(columns, columnIndex);
    const double crustMass = basaltMass + felsicMass;
    columns.crustInternalEnergyJoules[columnIndex] =
        crustMass *
        planetColumns::crustSpecificEnthalpyJoulesPerKilogram(285.0, crustMass > 0.0 ? (felsicMass / crustMass) : 0.0);
    columns.mantleInternalEnergyJoules[columnIndex] =
        columns.mantleMassKilograms[columnIndex] *
        planetColumns::mantleSpecificEnthalpyJoulesPerKilogram(mantleTemperatureKelvin);
    columns.plateVelocityEastMetersPerSecond[columnIndex] = 0.0;
    columns.plateVelocityNorthMetersPerSecond[columnIndex] = 0.0;
}

[[nodiscard]] time::PhysicalInterval makeMillionYearInterval(double millionYears) noexcept {
    return {
        .beginSeconds = time::ExactSeconds{0},
        .durationSeconds =
            time::ExactSeconds{static_cast<std::int64_t>(millionYears * 1.0e6 * chronology::secondsPerJulianYear)},
    };
}

[[nodiscard]] std::expected<planetColumns::PlanetColumns, std::string> initializeZeroSeedColumns(
    std::uint32_t subdivisionLevel) {
    planetColumns::PlanetParameters parameters{};
    parameters.subdivisionLevel = subdivisionLevel;
    parameters.seed = 0U;
    parameters.enableAtmosphere = false;
    return planetEvolution::initializePlanetColumns(parameters);
}

[[nodiscard]] bool verifyEnergyAndBitwiseParity(const planetColumns::PlanetColumns& parallelColumns,
                                                const planetColumns::PlanetColumns& serialColumns,
                                                const planetColumns::PlanetColumnBalance& initialBalance,
                                                double& relativeEnergyDriftOut) {
    const auto finalBalance = planetColumns::computePlanetColumnBalance(parallelColumns);
    relativeEnergyDriftOut =
        std::abs(finalBalance.mantleInternalEnergyJoules - initialBalance.mantleInternalEnergyJoules) /
        std::max(initialBalance.mantleInternalEnergyJoules, 1.0);
    return relativeEnergyDriftOut < 1.0e-13 && std::memcmp(parallelColumns.mantleInternalEnergyJoules.data(),
                                                           serialColumns.mantleInternalEnergyJoules.data(),
                                                           parallelColumns.columnCount() * sizeof(double)) == 0;
}

void checkArcheanAndModernChannelVelocityBounds(int& failures, core::WorkQueue& workQueue) {
    requireSimulationNear(failures, "Modern 1600 K channel viscosity remains 3.5e20 Pa*s",
                          columnMantle::computeEffectiveChannelViscosityPascalSeconds(1600.0), 3.5e20, 1.0e8, "Pa*s");
    const auto measurePeakSpeed = [&](double meanTemperatureKelvin, bool& conservationOkOut,
                                      double& driftOut) -> double {
        auto columns = initializeZeroSeedColumns(4U);
        if (!columns) {
            return -1.0;
        }
        const auto& grid = *columns->grid;
        for (std::uint32_t cellIndex = 0U; cellIndex < columns->columnCount(); ++cellIndex) {
            assignMantleLockInColumn(
                *columns, cellIndex,
                meanTemperatureKelvin + 80.0 * computeZonalLegendreMode(4U, grid.cellDirections[cellIndex].coordinateY),
                0.0);
        }
        columns->core.temperatureKelvin = meanTemperatureKelvin;
        auto serialColumns = *columns;
        const auto initialBalance = planetColumns::computePlanetColumnBalance(*columns);
        const auto oneMillionYears = makeMillionYearInterval(1.0);
        const auto parallelResult = columnMantle::evolveColumnMantle(*columns, oneMillionYears, {}, &workQueue);
        const auto serialResult = columnMantle::evolveColumnMantle(serialColumns, oneMillionYears, {}, nullptr);
        if (!parallelResult || !serialResult) {
            return -1.0;
        }
        conservationOkOut = verifyEnergyAndBitwiseParity(*columns, serialColumns, initialBalance, driftOut);
        return parallelResult->maximumMantleVelocityMetersPerSecond * 100.0 * chronology::secondsPerJulianYear;
    };
    bool archeanOk = false, modernOk = false;
    double drift = 1.0;
    const double archeanSpeed = measurePeakSpeed(1870.0, archeanOk, drift);
    const double modernSpeed = measurePeakSpeed(1600.0, modernOk, drift);
    if (currentTest.verbose) {
        std::printf("  [mantle-speed-bounds] archean=%.2f cm/yr modern=%.2f cm/yr (drift=%.2e)\n", archeanSpeed,
                    modernSpeed, drift);
    }
    requireSimulationCondition(
        failures,
        archeanSpeed >= 4.0 && archeanSpeed <= 18.0 && modernSpeed >= 1.5 && modernSpeed <= 9.0 && archeanOk &&
            modernOk,
        "Consistent channel depth and Archean dehydration viscosity bound mantle speeds with conservation and 1T==4T");
}

void checkInternallyHeatedMediumScaleGrowth(int& failures, core::WorkQueue& workQueue) {
    const auto projectAmplitude = [&](const planetColumns::PlanetColumns& target, std::uint32_t harmonicDegree) {
        double numerator = 0.0;
        double denominator = 0.0;
        for (std::uint32_t cellIndex = 0U; cellIndex < target.columnCount(); ++cellIndex) {
            const double mode =
                computeZonalLegendreMode(harmonicDegree, target.grid->cellDirections[cellIndex].coordinateY);
            const double weight = target.grid->cellSolidAnglesSteradians[cellIndex];
            numerator += weight * (target.mantleTemperatureKelvin[cellIndex] - 1860.0) * mode;
            denominator += weight * mode * mode;
        }
        return numerator / std::max(denominator, 1.0e-30);
    };
    const auto measureRetention = [&](std::uint32_t harmonicDegree) -> double {
        auto columns = initializeZeroSeedColumns(4U);
        if (!columns) {
            return -1.0;
        }
        for (std::uint32_t cellIndex = 0U; cellIndex < columns->columnCount(); ++cellIndex) {
            const double mode =
                computeZonalLegendreMode(harmonicDegree, columns->grid->cellDirections[cellIndex].coordinateY);
            assignMantleLockInColumn(*columns, cellIndex, 1860.0 + 20.0 * mode, 0.0);
        }
        columns->core.temperatureKelvin = 1860.0;
        const double beforeAmplitude = projectAmplitude(*columns, harmonicDegree);
        const auto result = columnMantle::evolveColumnMantle(*columns, makeMillionYearInterval(20.0), {}, &workQueue);
        return result.has_value() ? (projectAmplitude(*columns, harmonicDegree) / std::max(beforeAmplitude, 1.0e-30))
                                  : -1.0;
    };
    const double degreeFiveRetention = measureRetention(5U);
    const double degreeTwelveRetention = measureRetention(12U);
    if (currentTest.verbose) {
        std::printf("  [internally-heated-spectrum] l=5 retention=%.4f, l=12 retention=%.4f\n", degreeFiveRetention,
                    degreeTwelveRetention);
    }
    requireSimulationCondition(
        failures, degreeFiveRetention > 1.02 && degreeTwelveRetention > 0.0 && degreeTwelveRetention < 0.92,
        "Internally heated mantle convection grows l = 5 structure while damping l = 12 grid foam");
}

void checkInsulatingLidSuppressesColdSinkLockInAndReverses(int& failures, core::WorkQueue& workQueue) {
    const auto runColdCapScenario = [&](double capFelsicMeters, double& capAnomalyOut, double& driftOut) -> bool {
        auto columns = initializeZeroSeedColumns(3U);
        if (!columns) {
            return false;
        }
        const auto& grid = *columns->grid;
        constexpr double ambientTemperatureKelvin = 1860.0;
        for (std::uint32_t cellIndex = 0U; cellIndex < columns->columnCount(); ++cellIndex) {
            const bool insideCap = grid.cellDirections[cellIndex].coordinateX > 0.72;
            assignMantleLockInColumn(*columns, cellIndex,
                                     insideCap ? (ambientTemperatureKelvin - 85.0) : (ambientTemperatureKelvin + 15.0),
                                     insideCap ? capFelsicMeters : 0.0);
        }
        columns->core.temperatureKelvin = ambientTemperatureKelvin;
        planetColumns::computeColumnIsostasy(*columns);
        auto serialColumns = *columns;
        const auto initialBalance = planetColumns::computePlanetColumnBalance(*columns);
        const auto tenMillionYears = makeMillionYearInterval(10.0);
        for (std::uint32_t step = 0U; step < 25U; ++step) {
            if (!columnMantle::evolveColumnMantle(*columns, tenMillionYears, {}, &workQueue).has_value() ||
                !columnMantle::evolveColumnMantle(serialColumns, tenMillionYears, {}, nullptr).has_value()) {
                return false;
            }
        }
        if (!verifyEnergyAndBitwiseParity(*columns, serialColumns, initialBalance, driftOut)) {
            return false;
        }
        double totalWeight = 0.0, weightedTemperature = 0.0, capWeight = 0.0, capTemperature = 0.0;
        for (std::uint32_t cellIndex = 0U; cellIndex < columns->columnCount(); ++cellIndex) {
            const double weight = grid.cellSolidAnglesSteradians[cellIndex];
            const double temperature = columns->mantleTemperatureKelvin[cellIndex];
            totalWeight += weight;
            weightedTemperature += weight * temperature;
            if (grid.cellDirections[cellIndex].coordinateX > 0.72) {
                capWeight += weight;
                capTemperature += weight * temperature;
            }
        }
        capAnomalyOut =
            (capTemperature / std::max(capWeight, 1.0e-12)) - (weightedTemperature / std::max(totalWeight, 1.0e-12));
        return true;
    };
    double insulatedCapAnomaly = -999.0, bareCapAnomaly = -999.0, drift = 1.0;
    const bool insulatedOk = runColdCapScenario(35'000.0, insulatedCapAnomaly, drift);
    const bool bareOk = runColdCapScenario(0.0, bareCapAnomaly, drift);
    if (currentTest.verbose) {
        std::printf("  [lid-reversal 250 Myr] insulatedCapAnomaly=%+.1f K vs bareCapAnomaly=%+.1f K (drift=%.2e)\n",
                    insulatedCapAnomaly, bareCapAnomaly, drift);
    }
    requireSimulationCondition(
        failures, insulatedOk && bareOk && insulatedCapAnomaly > 0.0 && insulatedCapAnomaly > bareCapAnomaly + 60.0,
        "Buoyant insulating lid suppresses vertical downwelling lock-in and reverses a -85 K cold sink in 250 Myr");
}

} // namespace

int runColumnMantleConvectionLockInCoreTests() {
    int failures = 0;
    core::WorkQueue workQueue(4U);
    checkArcheanAndModernChannelVelocityBounds(failures, workQueue);
    checkInternallyHeatedMediumScaleGrowth(failures, workQueue);
    checkInsulatingLidSuppressesColdSinkLockInAndReverses(failures, workQueue);
    return failures;
}

} // namespace derivean::simulation::test
