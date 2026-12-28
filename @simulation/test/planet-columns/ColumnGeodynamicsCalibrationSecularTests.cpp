// Cohesive explicit-only secular geodynamics calibration suite (368 lines): verifies Hadean equilibrium, mature
// bimodal continental freeboard, passive-margin shelves, conservation, and 1T == 4T replay across L3-L5 seeds.
#include "SimulationTestSupport.hpp"

#include "chronology/constant/JulianTime.hpp"
#include "column-climate/fn/EvaluateLateralClimateHeatTransport.hpp"
#include "column-thermal/fn/ColumnThermalEvolutionSteps.hpp"
#include "column-thermal/fn/RadiativeEquilibrium.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/ColumnEnthalpy.hpp"
#include "planet-columns/fn/PlanetColumnBalance.hpp"
#include "planet-evolution/fn/AdvancePlanetColumns.hpp"
#include "planet-evolution/fn/InitializePlanetEvolution.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <vector>

namespace derivean::simulation::test {
namespace {

struct EpochCalibrationMetrics {
    double meanMantleTemperatureKelvin = 0.0;
    double minimumMantleAnomalyKelvin = 0.0;
    double maximumMantleAnomalyKelvin = 0.0;
    double coreTemperatureKelvin = 0.0;
    double coreMantleSuperheatKelvin = 0.0;
    double minimumBasaltKilometers = 0.0;
    double meanBasaltKilometers = 0.0;
    double ninetyFifthBasaltKilometers = 0.0;
    double maximumBasaltKilometers = 0.0;
    double continentalCrustMedianKilometers = 0.0;
    double maximumFelsicKilometers = 0.0;
    double maximumMantleSpeedCentimetersPerYear = 0.0;
    double maximumPlateSpeedCentimetersPerYear = 0.0;
    std::uint32_t peggedPlateColumnCount = 0U;
    double minimumElevationMeters = 0.0;
    double maximumElevationMeters = 0.0;
    double landAreaPercent = 0.0;
    double landMedianAboveSeaLevelMeters = 0.0;
    double shelfAreaTwoHundredFiftyMetersPercent = 0.0;
    double shelfAreaFiveHundredMetersPercent = 0.0;
    double shallowMarginTwoKilometersPercent = 0.0;
    double oceanMedianDepthMeters = 0.0;
    double landSnowPercent = 0.0;
    double meanSurfaceTemperatureKelvin = 0.0;
    double globalWaterEquivalentMeters = 0.0;
    double mantleWaterPartsPerMillion = 0.0;
};

[[nodiscard]] double computeQuantile(std::vector<double>& values, double quantile) noexcept {
    if (values.empty()) {
        return 0.0;
    }
    std::sort(values.begin(), values.end());
    const double scaledIndex = std::clamp(quantile, 0.0, 1.0) * static_cast<double>(values.size() - 1U);
    const std::size_t lowerIndex = static_cast<std::size_t>(std::floor(scaledIndex));
    const std::size_t upperIndex = std::min(values.size() - 1U, lowerIndex + 1U);
    const double weight = scaledIndex - static_cast<double>(lowerIndex);
    return values[lowerIndex] + weight * (values[upperIndex] - values[lowerIndex]);
}

[[nodiscard]] EpochCalibrationMetrics measureEpochCalibrationMetrics(const planetColumns::PlanetColumns& columns,
                                                                     core::WorkQueue& workQueue) {
    const auto& grid = *columns.grid;
    const std::uint32_t count = columns.columnCount();
    constexpr double waterDensity = planetColumns::referenceWaterDensityKilogramsPerCubicMeter;
    constexpr double centimetersPerYear = 100.0 * chronology::secondsPerJulianYear;

    double totalSolidAngle = 0.0;
    double totalAreaSquareMeters = 0.0;
    double weightedMantleTemperature = 0.0;
    double weightedSurfaceTemperature = 0.0;
    double deepOceanSeaLevelSum = 0.0;
    double deepOceanSolidAngle = 0.0;
    double totalSpatialWaterMass = 0.0;
    double totalMantleMass = 0.0;
    for (std::uint32_t index = 0U; index < count; ++index) {
        const double solidAngle = grid.cellSolidAnglesSteradians[index];
        const double area = std::max(grid.cellAreasSquareMeters[index], 1.0);
        totalSolidAngle += solidAngle;
        totalAreaSquareMeters += area;
        weightedMantleTemperature += solidAngle * columns.mantleTemperatureKelvin[index];
        weightedSurfaceTemperature += solidAngle * columns.surfaceTemperatureKelvin[index];
        const double waterMass = std::max(0.0, columns.waterMassKilograms[index]);
        totalSpatialWaterMass += waterMass;
        totalMantleMass += std::max(0.0, columns.mantleMassKilograms[index]);
        const double waterDepth = waterMass / (area * waterDensity);
        if (waterDepth > 200.0) {
            deepOceanSeaLevelSum += solidAngle * (columns.elevationMeters[index] + waterDepth);
            deepOceanSolidAngle += solidAngle;
        }
    }
    const double meanMantle = weightedMantleTemperature / std::max(totalSolidAngle, 1.0e-12);
    const double seaLevelMeters = deepOceanSolidAngle > 0.0 ? (deepOceanSeaLevelSum / deepOceanSolidAngle) : 0.0;
    const double mantleDepth = std::max(columns.parameters.referenceRadiusMeters - columns.core.radiusMeters, 0.0);
    const double lowerMantleAdiabat =
        meanMantle + planetColumns::computeMantleAdiabaticTemperatureRiseKelvin(
                         meanMantle, columns.parameters.surfaceGravityMetersPerSecondSquared, mantleDepth);

    std::vector<double> latitudeFactors;
    columnThermal::detail::computeNormalizedLatitudeInsolationFactors(grid, columns.parameters.uniformInsolationControl,
                                                                      latitudeFactors);
    std::vector<double> snowCover;
    static_cast<void>(columnClimate::evaluateTerrestrialSnowCoverAndMeanBareAlbedo(
        columns, latitudeFactors, columns.parameters.enableAtmosphere, totalSpatialWaterMass, snowCover, &workQueue));

    std::vector<double> basaltKilometers;
    std::vector<double> continentalCrustKilometers;
    std::vector<double> landAboveSeaLevelMeters;
    std::vector<double> oceanDepthMeters;
    basaltKilometers.reserve(count);

    EpochCalibrationMetrics metrics{};
    metrics.meanMantleTemperatureKelvin = meanMantle;
    metrics.coreTemperatureKelvin = columns.core.temperatureKelvin;
    metrics.coreMantleSuperheatKelvin = columns.core.temperatureKelvin - lowerMantleAdiabat;
    metrics.minimumBasaltKilometers = 1.0e9;
    metrics.minimumElevationMeters = 1.0e9;
    metrics.maximumElevationMeters = -1.0e9;
    metrics.meanSurfaceTemperatureKelvin = weightedSurfaceTemperature / std::max(totalSolidAngle, 1.0e-12);
    metrics.globalWaterEquivalentMeters =
        (totalSpatialWaterMass + columns.atmosphere.condensedSurfaceWaterMassKilograms) /
        (std::max(totalAreaSquareMeters, 1.0) * waterDensity);
    metrics.mantleWaterPartsPerMillion =
        1.0e6 * columns.atmosphere.mantleWaterMassKilograms / std::max(totalMantleMass, 1.0);

    double landSolidAngle = 0.0;
    double landSnowSolidAngle = 0.0;
    double shelfTwoHundredFiftySolidAngle = 0.0;
    double shelfFiveHundredSolidAngle = 0.0;
    double shallowMarginTwoKilometersSolidAngle = 0.0;
    double weightedBasalt = 0.0;

    for (std::uint32_t index = 0U; index < count; ++index) {
        const double solidAngle = grid.cellSolidAnglesSteradians[index];
        const double area = std::max(grid.cellAreasSquareMeters[index], 1.0);
        const double anomaly = columns.mantleTemperatureKelvin[index] - meanMantle;
        metrics.minimumMantleAnomalyKelvin = std::min(metrics.minimumMantleAnomalyKelvin, anomaly);
        metrics.maximumMantleAnomalyKelvin = std::max(metrics.maximumMantleAnomalyKelvin, anomaly);

        const double basaltThicknessKilometers = columns.basaltThicknessMeters[index] * 1.0e-3;
        const double felsicThicknessKilometers = columns.felsicThicknessMeters[index] * 1.0e-3;
        basaltKilometers.push_back(basaltThicknessKilometers);
        metrics.minimumBasaltKilometers = std::min(metrics.minimumBasaltKilometers, basaltThicknessKilometers);
        metrics.maximumBasaltKilometers = std::max(metrics.maximumBasaltKilometers, basaltThicknessKilometers);
        metrics.maximumFelsicKilometers = std::max(metrics.maximumFelsicKilometers, felsicThicknessKilometers);
        weightedBasalt += solidAngle * basaltThicknessKilometers;
        if (felsicThicknessKilometers >= 15.0) {
            continentalCrustKilometers.push_back(columns.crustalTotalThicknessMeters[index] * 1.0e-3);
        }

        const double mantleSpeed = std::hypot(columns.mantleVelocityEastMetersPerSecond[index],
                                              columns.mantleVelocityNorthMetersPerSecond[index]) *
                                   centimetersPerYear;
        const double plateSpeed = std::hypot(columns.plateVelocityEastMetersPerSecond[index],
                                             columns.plateVelocityNorthMetersPerSecond[index]) *
                                  centimetersPerYear;
        metrics.maximumMantleSpeedCentimetersPerYear =
            std::max(metrics.maximumMantleSpeedCentimetersPerYear, mantleSpeed);
        metrics.maximumPlateSpeedCentimetersPerYear = std::max(metrics.maximumPlateSpeedCentimetersPerYear, plateSpeed);
        if (plateSpeed >= 45.0) {
            ++metrics.peggedPlateColumnCount;
        }

        const double elevation = columns.elevationMeters[index];
        metrics.minimumElevationMeters = std::min(metrics.minimumElevationMeters, elevation);
        metrics.maximumElevationMeters = std::max(metrics.maximumElevationMeters, elevation);

        const double waterDepth = std::max(0.0, columns.waterMassKilograms[index]) / (area * waterDensity);
        const double relativeElevationMeters = elevation - seaLevelMeters;
        if (waterDepth <= 0.1) {
            landSolidAngle += solidAngle;
            landAboveSeaLevelMeters.push_back(relativeElevationMeters);
            const double snowFraction = index < snowCover.size() ? snowCover[index] : 0.0;
            if (snowFraction >= 0.5 || columns.surfaceIceFraction[index] >= 0.5) {
                landSnowSolidAngle += solidAngle;
            }
        } else {
            oceanDepthMeters.push_back(-relativeElevationMeters);
            if (relativeElevationMeters >= -250.0 && relativeElevationMeters <= 0.0) {
                shelfTwoHundredFiftySolidAngle += solidAngle;
            }
            if (relativeElevationMeters >= -500.0 && relativeElevationMeters <= 0.0) {
                shelfFiveHundredSolidAngle += solidAngle;
            }
            if (relativeElevationMeters >= -2000.0 && relativeElevationMeters <= 0.0) {
                shallowMarginTwoKilometersSolidAngle += solidAngle;
            }
        }
    }

    metrics.meanBasaltKilometers = weightedBasalt / std::max(totalSolidAngle, 1.0e-12);
    metrics.ninetyFifthBasaltKilometers = computeQuantile(basaltKilometers, 0.95);
    metrics.continentalCrustMedianKilometers = computeQuantile(continentalCrustKilometers, 0.50);
    metrics.landAreaPercent = 100.0 * landSolidAngle / std::max(totalSolidAngle, 1.0e-12);
    metrics.landMedianAboveSeaLevelMeters = computeQuantile(landAboveSeaLevelMeters, 0.50);
    metrics.shelfAreaTwoHundredFiftyMetersPercent =
        100.0 * shelfTwoHundredFiftySolidAngle / std::max(totalSolidAngle, 1.0e-12);
    metrics.shelfAreaFiveHundredMetersPercent = 100.0 * shelfFiveHundredSolidAngle / std::max(totalSolidAngle, 1.0e-12);
    metrics.shallowMarginTwoKilometersPercent =
        100.0 * shallowMarginTwoKilometersSolidAngle / std::max(totalSolidAngle, 1.0e-12);
    metrics.oceanMedianDepthMeters = computeQuantile(oceanDepthMeters, 0.50);
    metrics.landSnowPercent = landSolidAngle > 0.0 ? (100.0 * landSnowSolidAngle / landSolidAngle) : 0.0;
    return metrics;
}

[[nodiscard]] EpochCalibrationMetrics runCalibrationTrajectory(int& failures, std::uint32_t subdivisionLevel,
                                                               std::uint64_t seed,
                                                               const std::vector<double>& checkpointsMillionYears,
                                                               const char* label, bool verifyMatureHypsometry) {
    planetColumns::PlanetParameters parameters{};
    parameters.seed = seed;
    parameters.subdivisionLevel = subdivisionLevel;
    auto initialized = planetEvolution::initializePlanetColumns(parameters);
    requireSimulationCondition(failures, initialized.has_value(), "Calibration trajectory initializes");
    if (!initialized) {
        return {};
    }

    auto state = std::move(*initialized);
    const auto initialBalance = planetColumns::computePlanetColumnBalance(state);
    core::WorkQueue workQueue(4U);
    const planetEvolution::PlanetStepInputs inputs{.workQueue = &workQueue, .enableSurfaceErosion = true};
    const double secondsPerMillionYears = 1.0e6 * chronology::secondsPerJulianYear;
    double elapsedMillionYears = 0.0;
    EpochCalibrationMetrics latestMetrics = measureEpochCalibrationMetrics(state, workQueue);

    auto reportCheckpoint = [&](double epochMillionYears, const EpochCalibrationMetrics& metrics) {
        if (currentTest.verbose) {
            std::printf(
                "  [%s t=%6.1f] mantle=%.1fK[%+.0f..%+.0f] core=%.0fK(superheat=%+.0fK) "
                "basalt=[%.1f/%.1f/p95=%.1f/%.1f]km continent=%.1fkm maxFelsic=%.1fkm "
                "speeds=(%.1f,%.1f)cm/yr pegged=%u land=%.1f%% medianLand=%+.0fm "
                "shelf250=%.1f%% shelf500=%.1f%% margin2km=%.1f%% snow=%.1f%% water=%.0fm/%.0fppm\n",
                label, epochMillionYears, metrics.meanMantleTemperatureKelvin, metrics.minimumMantleAnomalyKelvin,
                metrics.maximumMantleAnomalyKelvin, metrics.coreTemperatureKelvin, metrics.coreMantleSuperheatKelvin,
                metrics.minimumBasaltKilometers, metrics.meanBasaltKilometers, metrics.ninetyFifthBasaltKilometers,
                metrics.maximumBasaltKilometers, metrics.continentalCrustMedianKilometers,
                metrics.maximumFelsicKilometers, metrics.maximumMantleSpeedCentimetersPerYear,
                metrics.maximumPlateSpeedCentimetersPerYear, metrics.peggedPlateColumnCount, metrics.landAreaPercent,
                metrics.landMedianAboveSeaLevelMeters, metrics.shelfAreaTwoHundredFiftyMetersPercent,
                metrics.shelfAreaFiveHundredMetersPercent, metrics.shallowMarginTwoKilometersPercent,
                metrics.landSnowPercent, metrics.globalWaterEquivalentMeters, metrics.mantleWaterPartsPerMillion);
            std::fflush(stdout);
        }
    };
    reportCheckpoint(0.0, latestMetrics);

    for (const double targetMillionYears : checkpointsMillionYears) {
        while (elapsedMillionYears + 1.0e-6 < targetMillionYears) {
            const double maximumStep = elapsedMillionYears < 10.0 ? 2.0 : (elapsedMillionYears < 150.0 ? 10.0 : 100.0);
            const double stepMillionYears = std::min(targetMillionYears - elapsedMillionYears, maximumStep);
            const time::PhysicalInterval interval{
                .beginSeconds = time::ExactSeconds{static_cast<std::int64_t>(
                    std::llround(elapsedMillionYears * secondsPerMillionYears))},
                .durationSeconds = time::ExactSeconds{static_cast<std::int64_t>(
                    std::llround(stepMillionYears * secondsPerMillionYears))},
            };
            auto next = planetEvolution::advancePlanetColumns(state, interval, inputs);
            requireSimulationCondition(failures, next.has_value(), "Calibration trajectory step succeeds");
            if (!next) {
                return latestMetrics;
            }
            state = std::move(next->columns);
            elapsedMillionYears += stepMillionYears;
        }
        latestMetrics = measureEpochCalibrationMetrics(state, workQueue);
        reportCheckpoint(elapsedMillionYears, latestMetrics);
        if (targetMillionYears <= 150.0 + 1.0e-6) {
            requireSimulationCondition(failures,
                                       latestMetrics.peggedPlateColumnCount == 0U &&
                                           latestMetrics.maximumPlateSpeedCentimetersPerYear < 35.0 &&
                                           latestMetrics.minimumMantleAnomalyKelvin > -220.0 &&
                                           latestMetrics.minimumElevationMeters > -6'000.0,
                                       "Hadean checkpoint avoids plate speed pegging, chilling spikes, and detonation");
        }
    }

    planetColumns::PlanetColumnBalance finalBalance{};
    const auto fullIntervalVerification = planetColumns::verifyPlanetColumnStepFromBalance(
        initialBalance, state, &workQueue, &finalBalance, elapsedMillionYears * secondsPerMillionYears);
    requireSimulationCondition(failures, fullIntervalVerification.has_value(),
                               "Calibration trajectory closes all 8 conserved mass invariants and 106-bit energy");
    const std::uint32_t maximumAllowedPeggedColumns = std::max(1U, state.columnCount() / 200U);
    if (verifyMatureHypsometry) {
        requireSimulationCondition(
            failures,
            latestMetrics.landMedianAboveSeaLevelMeters >= 300.0 &&
                latestMetrics.landMedianAboveSeaLevelMeters <= 1'150.0 &&
                latestMetrics.continentalCrustMedianKilometers >= 30.0 &&
                latestMetrics.continentalCrustMedianKilometers <= 40.0 && latestMetrics.landSnowPercent < 20.0 &&
                latestMetrics.peggedPlateColumnCount <= maximumAllowedPeggedColumns,
            "Mature planet achieves bimodal continental freeboard, 30-40 km crust, and low snow");
    }
    return latestMetrics;
}

void verifyThreadParityReplay(int& failures) {
    planetColumns::PlanetParameters parameters{};
    parameters.seed = 42U;
    parameters.subdivisionLevel = 3U;
    auto serialState = planetEvolution::initializePlanetColumns(parameters);
    auto parallelState = planetEvolution::initializePlanetColumns(parameters);
    requireSimulationCondition(failures, serialState.has_value() && parallelState.has_value(),
                               "Replay parity states initialize");
    if (!serialState || !parallelState) {
        return;
    }
    core::WorkQueue workQueue(4U);
    const double secondsPerMillionYears = 1.0e6 * chronology::secondsPerJulianYear;
    for (std::uint32_t stepIndex = 0U; stepIndex < 15U; ++stepIndex) {
        const time::PhysicalInterval interval{
            .beginSeconds = time::ExactSeconds{static_cast<std::int64_t>(
                std::llround(static_cast<double>(stepIndex) * 10.0 * secondsPerMillionYears))},
            .durationSeconds =
                time::ExactSeconds{static_cast<std::int64_t>(std::llround(10.0 * secondsPerMillionYears))},
        };
        const planetEvolution::PlanetStepInputs serialInputs{.workQueue = nullptr, .enableSurfaceErosion = true};
        const planetEvolution::PlanetStepInputs parallelInputs{.workQueue = &workQueue, .enableSurfaceErosion = true};
        auto nextSerial = planetEvolution::advancePlanetColumns(*serialState, interval, serialInputs);
        auto nextParallel = planetEvolution::advancePlanetColumns(*parallelState, interval, parallelInputs);
        requireSimulationCondition(failures, nextSerial.has_value() && nextParallel.has_value(),
                                   "Replay parity step succeeds");
        if (!nextSerial || !nextParallel) {
            return;
        }
        *serialState = std::move(nextSerial->columns);
        *parallelState = std::move(nextParallel->columns);
    }
    const std::size_t count = serialState->columnCount();
    const bool elevationMatch = std::memcmp(serialState->elevationMeters.data(), parallelState->elevationMeters.data(),
                                            count * sizeof(double)) == 0;
    const bool mantleEnergyMatch =
        std::memcmp(serialState->mantleInternalEnergyJoules.data(), parallelState->mantleInternalEnergyJoules.data(),
                    count * sizeof(double)) == 0;
    requireSimulationCondition(failures, elevationMatch && mantleEnergyMatch,
                               "Full 150 Myr Hadean evolution preserves exact 1T == 4T bitwise replay");
}

} // namespace

int runColumnGeodynamicsCalibrationSecularTests() {
    int failures = 0;
    const std::vector<double> fullCheckpoints{10.0, 46.0, 96.0, 150.0, 500.0, 1500.0, 3500.0, 4568.0};
    const std::vector<double> hadeanCheckpoints{10.0, 46.0, 96.0, 150.0};
    static_cast<void>(runCalibrationTrajectory(failures, 3U, 42U, fullCheckpoints, "L3-Seed42", true));
    const auto primaryL4 = runCalibrationTrajectory(failures, 4U, 42U, fullCheckpoints, "L4-Seed42", true);
    requireSimulationCondition(failures,
                               primaryL4.shelfAreaTwoHundredFiftyMetersPercent >= 2.5 &&
                                   primaryL4.shallowMarginTwoKilometersPercent >= 18.0,
                               "Primary L4 Seed 42 develops expanded passive continental shelves and margins");
    const auto controlL4 = runCalibrationTrajectory(failures, 4U, 13U, fullCheckpoints, "L4-Seed13", false);
    requireSimulationCondition(failures,
                               controlL4.continentalCrustMedianKilometers >= 30.0 &&
                                   controlL4.continentalCrustMedianKilometers <= 40.0 &&
                                   controlL4.landSnowPercent < 20.0,
                               "Control L4 Seed 13 maintains 30-40 km continental crust and low snow");
    static_cast<void>(runCalibrationTrajectory(failures, 5U, 42U, hadeanCheckpoints, "L5-Seed42-Hadean", false));
    verifyThreadParityReplay(failures);
    return failures;
}

} // namespace derivean::simulation::test
