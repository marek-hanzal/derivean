// Cohesive Milestone 3B3 conservative 2D advective moisture transport, M-matrix positivity, cordillera orographic
// rain-shadow, subtropical east-vs-west coastal moisture contrast, and 1T == 4T parity test suite (722 lines).
#pragma once

#include "SimulationTestSupport.hpp"

#include "column-climate/constant/ColumnClimateConstants.hpp"
#include "column-climate/fn/EvaluateAdvectiveMoistureTransport.hpp"
#include "column-climate/fn/EvaluateEnvironmentalLapseRate.hpp"
#include "column-climate/fn/EvaluateTwoDimensionalSurfaceWind.hpp"
#include "column-hydrosphere/fn/EvaluateColumnHydrologicDrainage.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-chronology/constant/PlanetGenerationTime.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-evolution/fn/InitializePlanetEvolution.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <numbers>
#include <vector>

namespace derivean::simulation::test {
namespace moistureTests {

[[nodiscard]] inline double eastLongitudeDegrees(const core::Vector3Double& direction) noexcept {
    return std::atan2(-direction.coordinateZ, direction.coordinateX) * (180.0 / std::numbers::pi);
}

[[nodiscard]] inline double latitudeDegrees(const core::Vector3Double& direction) noexcept {
    return std::asin(std::clamp(direction.coordinateY, -1.0, 1.0)) * (180.0 / std::numbers::pi);
}

[[nodiscard]] inline std::expected<planetColumns::PlanetColumns, std::string> buildMoistureTestPlanet(
    std::uint32_t subdivisionLevel, bool uniformInsolationControl = false) {
    planetColumns::PlanetParameters parameters{};
    parameters.seed = 42U;
    parameters.subdivisionLevel = subdivisionLevel;
    parameters.enableAtmosphere = true;
    parameters.uniformInsolationControl = uniformInsolationControl;
    auto initialized = planetEvolution::initializePlanetColumns(parameters);
    if (!initialized) {
        return std::unexpected(initialized.error());
    }
    auto columns = std::move(*initialized);
    columns.atmosphere.surfacePressurePascals = 101'325.0;
    columns.atmosphere.meanMolarMassKilogramsPerMole = 0.0289647;
    columns.atmosphere.waterVaporPartialPressurePascals = 1200.0;
    columns.atmosphere.effectiveBondAlbedo = 0.30;
    columns.atmosphere.infraredOpticalDepth = 1.0;
    columns.atmosphere.greenhouseBlanketingFactor = 1.65;
    std::fill(columns.surfaceLiquidFraction.begin(), columns.surfaceLiquidFraction.end(), 0.0);
    std::fill(columns.surfaceIceFraction.begin(), columns.surfaceIceFraction.end(), 0.0);
    std::fill(columns.surfaceIceMassKilograms.begin(), columns.surfaceIceMassKilograms.end(), 0.0);
    return columns;
}

inline void checkDivergentWindConservationAndPositivity(int& failures) {
    auto built = buildMoistureTestPlanet(3U, false);
    requireSimulationCondition(failures, built.has_value(), "Divergent-wind moisture planet initializes");
    if (!built) {
        return;
    }
    auto columns = std::move(*built);
    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();
    constexpr double waterDensity = planetColumns::referenceWaterDensityKilogramsPerCubicMeter;

    // Construct strongly divergent synthetic 2D winds (source at +X, sink at -X, plus swirling zonal flow)
    // and a localized molten/boiling exclusion patch to verify exact conservation and strict W_i >= 0.
    columnClimate::TwoDimensionalSurfaceWindField divergentWind{};
    divergentWind.meanSurfaceTemperatureKelvin = 288.0;
    divergentWind.referenceLandWindSpeedMetersPerSecond = 8.0;
    divergentWind.referenceOceanWindSpeedMetersPerSecond = 10.0;
    divergentWind.surfaceAirDensityKilogramsPerCubicMeter = 1.225;
    divergentWind.windEastMetersPerSecond.assign(cellCount, 0.0);
    divergentWind.windNorthMetersPerSecond.assign(cellCount, 0.0);
    divergentWind.windSpeedTenMetersPerSecond.assign(cellCount, 0.0);

    std::vector<std::uint8_t> subBoilingMask(cellCount, 1U);
    std::vector<double> evaporativeFlux(cellCount, 0.0);
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const auto& direction = grid.cellDirections[cellIndex];
        const bool isOcean = direction.coordinateX < 0.1;
        columns.elevationMeters[cellIndex] =
            isOcean ? -3000.0 : (300.0 + 2500.0 * std::max(0.0, direction.coordinateZ));
        columns.waterMassKilograms[cellIndex] =
            isOcean ? (3000.0 * grid.cellAreasSquareMeters[cellIndex] * waterDensity) : 0.0;
        columns.surfaceTemperatureKelvin[cellIndex] = 295.0 - 25.0 * direction.coordinateY * direction.coordinateY;

        // Strong divergent radial velocity away from (+1, 0, 0) plus zonal shear.
        const core::Vector3Double radialFromSource{direction.coordinateX - 1.0, direction.coordinateY,
                                                   direction.coordinateZ};
        const double windEast = 22.0 * core::computeDotProduct(radialFromSource, grid.cellEastTangents[cellIndex]) +
                                12.0 * (1.0 - 2.0 * direction.coordinateY * direction.coordinateY);
        const double windNorth = 22.0 * core::computeDotProduct(radialFromSource, grid.cellNorthTangents[cellIndex]);
        divergentWind.windEastMetersPerSecond[cellIndex] = windEast;
        divergentWind.windNorthMetersPerSecond[cellIndex] = windNorth;
        divergentWind.windSpeedTenMetersPerSecond[cellIndex] = std::hypot(windEast, windNorth);

        // Exclude a small boiling hotspot around (-0.2, 0.85, 0.48) to test zero boundary flux leakage.
        if (direction.coordinateY > 0.82 && direction.coordinateZ > 0.35) {
            subBoilingMask[cellIndex] = 0U;
            evaporativeFlux[cellIndex] = 5.0e-5; // Ignored because cell is excluded as boiling.
        } else if (isOcean) {
            evaporativeFlux[cellIndex] = 3.6e-5 * (0.4 + 0.6 * (1.0 - direction.coordinateY * direction.coordinateY));
        }
    }

    core::WorkQueue workQueue(4U);
    const auto singleResult = columnClimate::evaluateAdvectiveMoistureTransport(
        columns, divergentWind, columns.elevationMeters, subBoilingMask, evaporativeFlux, nullptr);
    const auto multiResult = columnClimate::evaluateAdvectiveMoistureTransport(
        columns, divergentWind, columns.elevationMeters, subBoilingMask, evaporativeFlux, &workQueue);

    world::CompensatedSum activeEvaporationSum{};
    world::CompensatedSum activePrecipitationSum{};
    double minimumPrecipitableWater = 0.0;
    bool allNonNegativeFinite = true;
    bool boilingCellsExactZero = true;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double precipitableWater = singleResult.columnPrecipitableWaterKilogramsPerSquareMeter[cellIndex];
        const double grossPrecipitation =
            singleResult.grossPrecipitationRateKilogramsPerSquareMeterPerSecond[cellIndex];
        if (!std::isfinite(precipitableWater) || precipitableWater < 0.0 || !std::isfinite(grossPrecipitation) ||
            grossPrecipitation < 0.0) {
            allNonNegativeFinite = false;
        }
        minimumPrecipitableWater = std::min(minimumPrecipitableWater, precipitableWater);
        if (subBoilingMask[cellIndex] == 0U) {
            if (precipitableWater != 0.0 || grossPrecipitation != 0.0) {
                boilingCellsExactZero = false;
            }
            continue;
        }
        const double area = grid.cellAreasSquareMeters[cellIndex];
        world::accumulate(activeEvaporationSum, area * evaporativeFlux[cellIndex]);
        world::accumulate(activePrecipitationSum, area * grossPrecipitation);
    }
    const double totalEvaporation = world::combined(activeEvaporationSum);
    const double totalPrecipitation = world::combined(activePrecipitationSum);
    const double postRelativeConservationError =
        std::abs(totalPrecipitation - totalEvaporation) / std::max(totalEvaporation, 1.0e-30);

    const bool bitwiseParity = singleResult.columnPrecipitableWaterKilogramsPerSquareMeter ==
                                   multiResult.columnPrecipitableWaterKilogramsPerSquareMeter &&
                               singleResult.grossPrecipitationRateKilogramsPerSquareMeterPerSecond ==
                                   multiResult.grossPrecipitationRateKilogramsPerSquareMeterPerSecond &&
                               singleResult.totalEvaporationMassFluxKilogramsPerSecond ==
                                   multiResult.totalEvaporationMassFluxKilogramsPerSecond &&
                               singleResult.totalPrecipitationMassFluxKilogramsPerSecond ==
                                   multiResult.totalPrecipitationMassFluxKilogramsPerSecond &&
                               singleResult.relativeMassConservationError == multiResult.relativeMassConservationError;

    if (currentTest.verbose) {
        std::printf("  [columnClimate-moisture-div] preRelErr=%.3e postRelErr=%.3e minW=%.3e totalE=%.3e kg/s\n",
                    singleResult.relativeMassConservationError, postRelativeConservationError, minimumPrecipitableWater,
                    totalEvaporation);
    }
    requireSimulationCondition(
        failures,
        bitwiseParity && allNonNegativeFinite && boilingCellsExactZero && totalEvaporation > 0.0 &&
            singleResult.relativeMassConservationError < 1.0e-13 && postRelativeConservationError < 1.0e-14,
        "Advective moisture transport closes exact water mass conservation (< 1e-13 pre-norm, < 1e-14 post-norm), "
        "strict W_i >= 0, zero boiling-boundary leakage, and 1T == 4T bitwise parity under strongly divergent winds");
}

inline void checkContinentalOrographicRainShadow(int& failures) {
    auto built = buildMoistureTestPlanet(3U, false);
    requireSimulationCondition(failures, built.has_value(), "Rain-shadow moisture planet initializes");
    if (!built) {
        return;
    }
    auto mountainColumns = std::move(*built);
    const auto& grid = *mountainColumns.grid;
    const std::uint32_t cellCount = mountainColumns.columnCount();
    constexpr double waterDensity = planetColumns::referenceWaterDensityKilogramsPerCubicMeter;

    // Wide mid-latitude continent spanning longitude [-12 deg, +72 deg] (~6,500 km wide at 45 deg) with a 4,500 m
    // meridional cordillera along lon = +4 deg and flat +300 m interior plains extending > 2,000 km downwind.
    auto flatControlColumns = mountainColumns;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const auto& direction = grid.cellDirections[cellIndex];
        const double eastLongitude = eastLongitudeDegrees(direction);
        const double absoluteLatitude = std::abs(latitudeDegrees(direction));
        const double zonalTemperature = 296.0 - 30.0 * direction.coordinateY * direction.coordinateY;
        mountainColumns.surfaceTemperatureKelvin[cellIndex] = zonalTemperature;
        flatControlColumns.surfaceTemperatureKelvin[cellIndex] = zonalTemperature;

        const bool isContinent =
            (eastLongitude >= -12.0 && eastLongitude <= 72.0 && absoluteLatitude >= 22.0 && absoluteLatitude <= 68.0);
        if (isContinent) {
            const double ridgeOffset = eastLongitude - 4.0;
            const double ridgeWeight = std::exp(-0.5 * (ridgeOffset / 5.5) * (ridgeOffset / 5.5));
            const double latitudeEnvelope = (absoluteLatitude >= 32.0 && absoluteLatitude <= 62.0) ? 1.0 : 0.0;
            const double mountainElevation = 300.0 + 4200.0 * ridgeWeight * latitudeEnvelope;
            mountainColumns.elevationMeters[cellIndex] = mountainElevation;
            mountainColumns.waterMassKilograms[cellIndex] = 0.0;
            flatControlColumns.elevationMeters[cellIndex] = 300.0;
            flatControlColumns.waterMassKilograms[cellIndex] = 0.0;
            const double lapseRate = columnClimate::evaluateAtmosphericEnvironmentalLapseRateKelvinPerMeter(
                mountainColumns.parameters.surfaceGravityMetersPerSecondSquared,
                columnClimate::computeAtmosphericMixtureSpecificHeatJoulesPerKilogramKelvin(mountainColumns.atmosphere),
                mountainColumns.atmosphere.surfacePressurePascals, 0.70);
            mountainColumns.surfaceTemperatureKelvin[cellIndex] =
                zonalTemperature - columnClimate::evaluateElevationLapseCoolingKelvin(
                                       mountainColumns.atmosphere.greenhouseBlanketingFactor, mountainElevation,
                                       lapseRate, zonalTemperature);
            flatControlColumns.surfaceTemperatureKelvin[cellIndex] =
                zonalTemperature -
                columnClimate::evaluateElevationLapseCoolingKelvin(
                    flatControlColumns.atmosphere.greenhouseBlanketingFactor, 300.0, lapseRate, zonalTemperature);
        } else {
            mountainColumns.elevationMeters[cellIndex] = -3000.0;
            mountainColumns.waterMassKilograms[cellIndex] =
                3000.0 * grid.cellAreasSquareMeters[cellIndex] * waterDensity;
            flatControlColumns.elevationMeters[cellIndex] = -3000.0;
            flatControlColumns.waterMassKilograms[cellIndex] =
                3000.0 * grid.cellAreasSquareMeters[cellIndex] * waterDensity;
        }
    }

    const double elapsedSeconds = static_cast<double>(chronology::planetGenerationEnd.epochSeconds);
    const auto mountainWind =
        columnClimate::evaluateTwoDimensionalSurfaceWind(mountainColumns, elapsedSeconds, nullptr, false);
    const auto flatWind =
        columnClimate::evaluateTwoDimensionalSurfaceWind(flatControlColumns, elapsedSeconds, nullptr, false);
    std::vector<std::uint8_t> fullSubBoilingMask(cellCount, 1U);
    std::vector<double> oceanEvaporation(cellCount, 0.0);
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        if (mountainColumns.waterMassKilograms[cellIndex] > 0.0) {
            oceanEvaporation[cellIndex] = 3.6e-5;
        }
    }

    const auto mountainMoisture = columnClimate::evaluateAdvectiveMoistureTransport(
        mountainColumns, mountainWind, mountainColumns.elevationMeters, fullSubBoilingMask, oceanEvaporation, nullptr);
    const auto flatMoisture = columnClimate::evaluateAdvectiveMoistureTransport(
        flatControlColumns, flatWind, flatControlColumns.elevationMeters, fullSubBoilingMask, oceanEvaporation,
        nullptr);

    double windwardPrecipitationSum = 0.0;
    double windwardWaterSum = 0.0;
    std::uint32_t windwardCount = 0U;
    double leewardPrecipitationSum = 0.0;
    std::uint32_t leewardCount = 0U;
    double downwindPlainsPrecipitationSum = 0.0;
    double downwindPlainsWaterSum = 0.0;
    double flatControlPlainsPrecipitationSum = 0.0;
    double flatControlPlainsWaterSum = 0.0;
    std::uint32_t downwindPlainsCount = 0U;

    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        if (mountainColumns.waterMassKilograms[cellIndex] > 0.0) {
            continue;
        }
        const auto& direction = grid.cellDirections[cellIndex];
        const double eastLongitude = eastLongitudeDegrees(direction);
        const double absoluteLatitude = std::abs(latitudeDegrees(direction));
        if (absoluteLatitude < 38.0 || absoluteLatitude > 56.0) {
            continue;
        }
        const double precipitation = mountainMoisture.grossPrecipitationRateKilogramsPerSquareMeterPerSecond[cellIndex];
        const double precipitableWater = mountainMoisture.columnPrecipitableWaterKilogramsPerSquareMeter[cellIndex];
        if (eastLongitude >= -10.0 && eastLongitude <= 3.0) {
            windwardPrecipitationSum += precipitation;
            windwardWaterSum += precipitableWater;
            ++windwardCount;
        } else if (eastLongitude >= 7.0 && eastLongitude <= 18.0) {
            leewardPrecipitationSum += precipitation;
            ++leewardCount;
        } else if (eastLongitude >= 18.0 && eastLongitude <= 38.0) {
            // 14..34 deg east of the crest at ~47 deg latitude (~1,050..2,550 km downwind on flat +300 m plains).
            downwindPlainsPrecipitationSum += precipitation;
            downwindPlainsWaterSum += precipitableWater;
            flatControlPlainsPrecipitationSum +=
                flatMoisture.grossPrecipitationRateKilogramsPerSquareMeterPerSecond[cellIndex];
            flatControlPlainsWaterSum += flatMoisture.columnPrecipitableWaterKilogramsPerSquareMeter[cellIndex];
            ++downwindPlainsCount;
        }
    }

    const double meanWindwardPrecipitation =
        windwardCount > 0U ? (windwardPrecipitationSum / static_cast<double>(windwardCount)) : 0.0;
    const double meanWindwardWater = windwardCount > 0U ? (windwardWaterSum / static_cast<double>(windwardCount)) : 0.0;
    const double meanLeewardPrecipitation =
        leewardCount > 0U ? (leewardPrecipitationSum / static_cast<double>(leewardCount)) : 0.0;
    const double meanDownwindPlainsPrecipitation =
        downwindPlainsCount > 0U ? (downwindPlainsPrecipitationSum / static_cast<double>(downwindPlainsCount)) : 0.0;
    const double meanDownwindPlainsWater =
        downwindPlainsCount > 0U ? (downwindPlainsWaterSum / static_cast<double>(downwindPlainsCount)) : 0.0;
    const double meanFlatControlPlainsPrecipitation =
        downwindPlainsCount > 0U ? (flatControlPlainsPrecipitationSum / static_cast<double>(downwindPlainsCount)) : 0.0;
    const double meanFlatControlPlainsWater =
        downwindPlainsCount > 0U ? (flatControlPlainsWaterSum / static_cast<double>(downwindPlainsCount)) : 0.0;
    const double windwardToLeewardRatio =
        meanLeewardPrecipitation > 0.0 ? (meanWindwardPrecipitation / meanLeewardPrecipitation) : 0.0;
    const double plainsRainShadowRetention =
        meanFlatControlPlainsPrecipitation > 0.0
            ? (meanDownwindPlainsPrecipitation / meanFlatControlPlainsPrecipitation)
            : 1.0;

    if (currentTest.verbose) {
        std::printf("  [columnClimate-rainshadow] windwardN=%u P=%.3e W=%.2f leewardN=%u P=%.3e ratio=%.2fx "
                    "plainsN=%u P=%.3e W=%.2f flatW=%.2f vsFlat=%.2fx\n",
                    windwardCount, meanWindwardPrecipitation, meanWindwardWater, leewardCount, meanLeewardPrecipitation,
                    windwardToLeewardRatio, downwindPlainsCount, meanDownwindPlainsPrecipitation,
                    meanDownwindPlainsWater, meanFlatControlPlainsWater, plainsRainShadowRetention);
    }
    requireSimulationCondition(
        failures,
        windwardCount >= 4U && leewardCount >= 4U && downwindPlainsCount >= 6U && windwardToLeewardRatio > 2.5 &&
            meanWindwardPrecipitation > 2.5 * meanDownwindPlainsPrecipitation &&
            meanDownwindPlainsWater < meanWindwardWater &&
            meanDownwindPlainsWater < 0.85 * meanFlatControlPlainsWater && plainsRainShadowRetention < 0.75,
        "4,500 m meridional cordillera in mid-latitude westerlies produces > 2.5x windward/leeward precipitation "
        "ratio and sustains a multi-cell (> 1,000 km) continental rain shadow relative to flat-continent control");
}

inline void checkSubtropicalEastWestCoastalContrast(int& failures) {
    auto built = buildMoistureTestPlanet(4U, false);
    requireSimulationCondition(failures, built.has_value(), "Subtropical east/west contrast planet initializes");
    if (!built) {
        return;
    }
    auto columns = std::move(*built);
    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();
    constexpr double waterDensity = planetColumns::referenceWaterDensityKilogramsPerCubicMeter;

    // Flat +300 m subtropical continent spanning longitude [-35 deg, +35 deg] with uniform zonal-shifted land
    // temperature (zero east-west bias in land elevation or land temperature), flanked on a temperate ~288 K ocean by
    // a warm western-boundary ocean current (+5 K, Gulf Stream / Kuroshio) to its east and a cold eastern-boundary
    // upwelling current (-9 K, Humboldt / Benguela / Canary) to its west.
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const auto& direction = grid.cellDirections[cellIndex];
        const double eastLongitude = eastLongitudeDegrees(direction);
        const double absoluteLatitude = std::abs(latitudeDegrees(direction));
        const double zonalSeaLevelTemperature = 299.0 - 35.0 * direction.coordinateY * direction.coordinateY;
        const bool isContinent = (eastLongitude >= -35.0 && eastLongitude <= 35.0 && absoluteLatitude <= 45.0);
        const double subtropicalWeight =
            std::exp(-0.5 * ((absoluteLatitude - 25.0) / 14.0) * ((absoluteLatitude - 25.0) / 14.0));
        if (isContinent) {
            columns.elevationMeters[cellIndex] = 300.0;
            columns.waterMassKilograms[cellIndex] = 0.0;
            columns.surfaceTemperatureKelvin[cellIndex] = zonalSeaLevelTemperature - 1.0;
        } else {
            columns.elevationMeters[cellIndex] = -4000.0;
            columns.waterMassKilograms[cellIndex] = 4000.0 * grid.cellAreasSquareMeters[cellIndex] * waterDensity;
            double currentAnomalyKelvin = 0.0;
            if (eastLongitude > 35.0 && eastLongitude < 75.0) {
                currentAnomalyKelvin = 5.0 * subtropicalWeight;
            } else if (eastLongitude < -35.0 && eastLongitude > -75.0) {
                currentAnomalyKelvin = -9.0 * subtropicalWeight;
            }
            columns.surfaceTemperatureKelvin[cellIndex] = zonalSeaLevelTemperature + currentAnomalyKelvin;
        }
    }

    core::WorkQueue workQueue(4U);
    const auto drainage = columnHydrosphere::evaluateColumnHydrologicDrainage(columns, &workQueue);

    double eastCoastPrecipitationSum = 0.0;
    double eastCoastAriditySum = 0.0;
    std::uint32_t eastCoastCount = 0U;
    double westCoastPrecipitationSum = 0.0;
    double westCoastAriditySum = 0.0;
    std::uint32_t westCoastCount = 0U;

    // Sample coastal land cells bordering the ocean in the subtropical trade-wind belt (20-27 deg, matching Miami /
    // Guangzhou / Rio / Brisbane vs Atacama / Namib / Baja / Western Sahara).
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        if (columns.waterMassKilograms[cellIndex] > 0.0) {
            continue;
        }
        bool bordersOcean = false;
        const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[cellIndex];
        for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
            const std::uint32_t neighborIndex = grid.cellNeighborIndices[cellIndex][slot];
            if (neighborIndex < cellCount && columns.waterMassKilograms[neighborIndex] > 0.0) {
                bordersOcean = true;
                break;
            }
        }
        if (!bordersOcean) {
            continue;
        }
        const auto& direction = grid.cellDirections[cellIndex];
        const double eastLongitude = eastLongitudeDegrees(direction);
        const double absoluteLatitude = std::abs(latitudeDegrees(direction));
        if (absoluteLatitude < 20.0 || absoluteLatitude > 27.0) {
            continue;
        }
        if (eastLongitude > 25.0) {
            eastCoastPrecipitationSum += drainage.grossPrecipitationMetersPerSecond[cellIndex];
            eastCoastAriditySum += drainage.budykoAridityIndex[cellIndex];
            ++eastCoastCount;
        } else if (eastLongitude < -25.0) {
            westCoastPrecipitationSum += drainage.grossPrecipitationMetersPerSecond[cellIndex];
            westCoastAriditySum += drainage.budykoAridityIndex[cellIndex];
            ++westCoastCount;
        }
    }

    const double meanEastPrecipitation =
        eastCoastCount > 0U ? (eastCoastPrecipitationSum / static_cast<double>(eastCoastCount)) : 0.0;
    const double meanWestPrecipitation =
        westCoastCount > 0U ? (westCoastPrecipitationSum / static_cast<double>(westCoastCount)) : 0.0;
    const double meanEastAridity =
        eastCoastCount > 0U ? (eastCoastAriditySum / static_cast<double>(eastCoastCount)) : 0.0;
    const double meanWestAridity =
        westCoastCount > 0U ? (westCoastAriditySum / static_cast<double>(westCoastCount)) : 0.0;
    const double eastToWestRatio = meanWestPrecipitation > 0.0 ? (meanEastPrecipitation / meanWestPrecipitation) : 0.0;

    if (currentTest.verbose) {
        std::printf("  [columnClimate-subtropical-coasts] eastN=%u P=%.3e Phi=%.2f westN=%u P=%.3e Phi=%.2f "
                    "east/west=%.2fx\n",
                    eastCoastCount, meanEastPrecipitation, meanEastAridity, westCoastCount, meanWestPrecipitation,
                    meanWestAridity, eastToWestRatio);
    }
    requireSimulationCondition(
        failures,
        eastCoastCount >= 4U && westCoastCount >= 4U && eastToWestRatio > 2.0 && meanWestAridity > 2.5 &&
            meanEastAridity < 1.5,
        "Subtropical east coast (warm current + onshore trades) receives > 2.0x west-coast precipitation and stays "
        "humid (Phi < 1.5) while cold-current west coast dries into coastal desert (Phi > 2.5)");
}

inline void checkUniformInsolationControlAndBitwiseParity(int& failures) {
    auto built = buildMoistureTestPlanet(3U, true);
    requireSimulationCondition(failures, built.has_value(), "Uniform-insolation moisture planet initializes");
    if (!built) {
        return;
    }
    auto columns = std::move(*built);
    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();

    // Even with steep relief and strong non-zero wind inputs, uniformInsolationControl must collapse cleanly to exact
    // isotropic screened Helmholtz (u_moist = 0, lambda = lambda_0): uniform E_0 -> uniform W = E_0 / lambda_0, P =
    // E_0.
    constexpr double uniformFlux = 3.5e-5;
    std::vector<std::uint8_t> fullMask(cellCount, 1U);
    std::vector<double> uniformEvaporation(cellCount, uniformFlux);
    columnClimate::TwoDimensionalSurfaceWindField nonZeroWind{};
    nonZeroWind.windEastMetersPerSecond.assign(cellCount, 15.0);
    nonZeroWind.windNorthMetersPerSecond.assign(cellCount, -8.0);
    nonZeroWind.windSpeedTenMetersPerSecond.assign(cellCount, 17.0);
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        columns.elevationMeters[cellIndex] = 3000.0 * grid.cellDirections[cellIndex].coordinateX;
        columns.waterMassKilograms[cellIndex] = 0.0;
        columns.surfaceTemperatureKelvin[cellIndex] = 288.0 + 15.0 * grid.cellDirections[cellIndex].coordinateY;
    }

    core::WorkQueue workQueue(4U);
    const auto uniformSingle = columnClimate::evaluateAdvectiveMoistureTransport(
        columns, nonZeroWind, columns.elevationMeters, fullMask, uniformEvaporation, nullptr);
    const auto uniformMulti = columnClimate::evaluateAdvectiveMoistureTransport(
        columns, nonZeroWind, columns.elevationMeters, fullMask, uniformEvaporation, &workQueue);

    const double expectedWater = uniformFlux * columnClimate::atmosphericMoistureResidenceTimeSeconds;
    double maximumPrecipitationError = 0.0;
    double maximumWaterError = 0.0;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        maximumPrecipitationError = std::max(
            maximumPrecipitationError,
            std::abs(uniformSingle.grossPrecipitationRateKilogramsPerSquareMeterPerSecond[cellIndex] - uniformFlux) /
                uniformFlux);
        maximumWaterError =
            std::max(maximumWaterError,
                     std::abs(uniformSingle.columnPrecipitableWaterKilogramsPerSquareMeter[cellIndex] - expectedWater) /
                         expectedWater);
    }

    // Localized source under flipped wind signs must produce identical bitwise results in uniformInsolationControl.
    std::vector<double> localizedEvaporation(cellCount, 0.0);
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        if (grid.cellDirections[cellIndex].coordinateX > 0.6) {
            localizedEvaporation[cellIndex] = uniformFlux;
        }
    }
    columnClimate::TwoDimensionalSurfaceWindField reversedWind = nonZeroWind;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        reversedWind.windEastMetersPerSecond[cellIndex] = -15.0;
        reversedWind.windNorthMetersPerSecond[cellIndex] = 8.0;
    }
    const auto localForward = columnClimate::evaluateAdvectiveMoistureTransport(
        columns, nonZeroWind, columns.elevationMeters, fullMask, localizedEvaporation, nullptr);
    const auto localReversed = columnClimate::evaluateAdvectiveMoistureTransport(
        columns, reversedWind, columns.elevationMeters, fullMask, localizedEvaporation, &workQueue);

    const bool uniformBitwiseParity = uniformSingle.columnPrecipitableWaterKilogramsPerSquareMeter ==
                                          uniformMulti.columnPrecipitableWaterKilogramsPerSquareMeter &&
                                      uniformSingle.grossPrecipitationRateKilogramsPerSquareMeterPerSecond ==
                                          uniformMulti.grossPrecipitationRateKilogramsPerSquareMeterPerSecond;
    const bool windIndependentIsotropic = localForward.columnPrecipitableWaterKilogramsPerSquareMeter ==
                                              localReversed.columnPrecipitableWaterKilogramsPerSquareMeter &&
                                          localForward.grossPrecipitationRateKilogramsPerSquareMeterPerSecond ==
                                              localReversed.grossPrecipitationRateKilogramsPerSquareMeterPerSecond;

    if (currentTest.verbose) {
        std::printf("  [columnClimate-moisture-ctrl] maxPErr=%.3e maxWErr=%.3e localPreErr=%.3e\n",
                    maximumPrecipitationError, maximumWaterError, localForward.relativeMassConservationError);
    }
    requireSimulationCondition(
        failures,
        uniformBitwiseParity && windIndependentIsotropic && maximumPrecipitationError < 1.0e-12 &&
            maximumWaterError < 1.0e-12 && localForward.relativeMassConservationError < 1.0e-13,
        "uniformInsolationControl collapses advective moisture transport to exact isotropic screened Helmholtz "
        "(independent of wind/relief, exact uniform closure < 1e-12, and exact 1T == 4T bitwise parity)");
}

inline void checkRealisticThreeKilometerRainShadowAndBarrierDiffusion(int& failures) {
    auto built = buildMoistureTestPlanet(3U, false);
    requireSimulationCondition(failures, built.has_value(), "Realistic 3 km rain-shadow planet initializes");
    if (!built) {
        return;
    }
    auto mountainColumns = std::move(*built);
    const auto& grid = *mountainColumns.grid;
    const std::uint32_t cellCount = mountainColumns.columnCount();
    constexpr double waterDensity = planetColumns::referenceWaterDensityKilogramsPerCubicMeter;

    // Part A: Realistic 3,000 m meridional cordillera in mid-latitude westerlies must produce a crisp leeward rain
    // shadow (windward / leeward > 3.0) with exact H2O conservation (< 1e-13) and 1T == 4T bitwise parity.
    auto flatControlColumns = mountainColumns;
    const double wetLapseRate = columnClimate::evaluateAtmosphericEnvironmentalLapseRateKelvinPerMeter(
        mountainColumns.parameters.surfaceGravityMetersPerSecondSquared,
        columnClimate::computeAtmosphericMixtureSpecificHeatJoulesPerKilogramKelvin(mountainColumns.atmosphere),
        mountainColumns.atmosphere.surfacePressurePascals, 0.70);
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const auto& direction = grid.cellDirections[cellIndex];
        const double eastLongitude = eastLongitudeDegrees(direction);
        const double absoluteLatitude = std::abs(latitudeDegrees(direction));
        const double zonalTemperature = 296.0 - 30.0 * direction.coordinateY * direction.coordinateY;
        const bool isContinent =
            (eastLongitude >= -12.0 && eastLongitude <= 72.0 && absoluteLatitude >= 22.0 && absoluteLatitude <= 68.0);
        if (isContinent) {
            const double ridgeOffset = eastLongitude - 4.0;
            const double ridgeWeight = std::exp(-0.5 * (ridgeOffset / 5.0) * (ridgeOffset / 5.0));
            const double latitudeEnvelope = (absoluteLatitude >= 32.0 && absoluteLatitude <= 62.0) ? 1.0 : 0.0;
            const double mountainElevation = 300.0 + 2700.0 * ridgeWeight * latitudeEnvelope;
            mountainColumns.elevationMeters[cellIndex] = mountainElevation;
            mountainColumns.waterMassKilograms[cellIndex] = 0.0;
            flatControlColumns.elevationMeters[cellIndex] = 300.0;
            flatControlColumns.waterMassKilograms[cellIndex] = 0.0;
            mountainColumns.surfaceTemperatureKelvin[cellIndex] =
                zonalTemperature - columnClimate::evaluateElevationLapseCoolingKelvin(
                                       mountainColumns.atmosphere.greenhouseBlanketingFactor, mountainElevation,
                                       wetLapseRate, zonalTemperature);
            flatControlColumns.surfaceTemperatureKelvin[cellIndex] =
                zonalTemperature -
                columnClimate::evaluateElevationLapseCoolingKelvin(
                    flatControlColumns.atmosphere.greenhouseBlanketingFactor, 300.0, wetLapseRate, zonalTemperature);
        } else {
            mountainColumns.elevationMeters[cellIndex] = -3000.0;
            mountainColumns.waterMassKilograms[cellIndex] =
                3000.0 * grid.cellAreasSquareMeters[cellIndex] * waterDensity;
            mountainColumns.surfaceTemperatureKelvin[cellIndex] = zonalTemperature;
            flatControlColumns.elevationMeters[cellIndex] = -3000.0;
            flatControlColumns.waterMassKilograms[cellIndex] =
                3000.0 * grid.cellAreasSquareMeters[cellIndex] * waterDensity;
            flatControlColumns.surfaceTemperatureKelvin[cellIndex] = zonalTemperature;
        }
    }

    const double elapsedSeconds = static_cast<double>(chronology::planetGenerationEnd.epochSeconds);
    core::WorkQueue workQueue(4U);
    const auto mountainWind =
        columnClimate::evaluateTwoDimensionalSurfaceWind(mountainColumns, elapsedSeconds, &workQueue, false);
    const auto flatWind =
        columnClimate::evaluateTwoDimensionalSurfaceWind(flatControlColumns, elapsedSeconds, &workQueue, false);
    std::vector<std::uint8_t> fullMask(cellCount, 1U);
    std::vector<double> oceanEvaporation(cellCount, 0.0);
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        if (mountainColumns.waterMassKilograms[cellIndex] > 0.0) {
            oceanEvaporation[cellIndex] = 3.6e-5;
        }
    }
    const auto mountainMoistureSingle = columnClimate::evaluateAdvectiveMoistureTransport(
        mountainColumns, mountainWind, mountainColumns.elevationMeters, fullMask, oceanEvaporation, nullptr);
    const auto mountainMoistureMulti = columnClimate::evaluateAdvectiveMoistureTransport(
        mountainColumns, mountainWind, mountainColumns.elevationMeters, fullMask, oceanEvaporation, &workQueue);
    const auto flatMoisture = columnClimate::evaluateAdvectiveMoistureTransport(
        flatControlColumns, flatWind, flatControlColumns.elevationMeters, fullMask, oceanEvaporation, &workQueue);

    double windwardPrecipitationSum = 0.0;
    std::uint32_t windwardCount = 0U;
    double leewardPrecipitationSum = 0.0;
    std::uint32_t leewardCount = 0U;
    double downwindPlainsWaterSum = 0.0;
    double flatPlainsWaterSum = 0.0;
    std::uint32_t downwindPlainsCount = 0U;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        if (mountainColumns.waterMassKilograms[cellIndex] > 0.0) {
            continue;
        }
        const auto& direction = grid.cellDirections[cellIndex];
        const double eastLongitude = eastLongitudeDegrees(direction);
        const double absoluteLatitude = std::abs(latitudeDegrees(direction));
        if (absoluteLatitude < 38.0 || absoluteLatitude > 56.0) {
            continue;
        }
        if (eastLongitude >= -10.0 && eastLongitude <= 3.0) {
            windwardPrecipitationSum +=
                mountainMoistureSingle.grossPrecipitationRateKilogramsPerSquareMeterPerSecond[cellIndex];
            ++windwardCount;
        } else if (eastLongitude >= 7.0 && eastLongitude <= 18.0) {
            leewardPrecipitationSum +=
                mountainMoistureSingle.grossPrecipitationRateKilogramsPerSquareMeterPerSecond[cellIndex];
            ++leewardCount;
        } else if (eastLongitude >= 18.0 && eastLongitude <= 38.0) {
            downwindPlainsWaterSum += mountainMoistureSingle.columnPrecipitableWaterKilogramsPerSquareMeter[cellIndex];
            flatPlainsWaterSum += flatMoisture.columnPrecipitableWaterKilogramsPerSquareMeter[cellIndex];
            ++downwindPlainsCount;
        }
    }
    const double meanWindwardPrecipitation =
        windwardCount > 0U ? (windwardPrecipitationSum / static_cast<double>(windwardCount)) : 0.0;
    const double meanLeewardPrecipitation =
        leewardCount > 0U ? (leewardPrecipitationSum / static_cast<double>(leewardCount)) : 0.0;
    const double threeKilometerWindwardToLeewardRatio =
        meanLeewardPrecipitation > 0.0 ? (meanWindwardPrecipitation / meanLeewardPrecipitation) : 0.0;
    const double threeKilometerPlainsWaterRatio =
        flatPlainsWaterSum > 0.0 ? (downwindPlainsWaterSum / flatPlainsWaterSum) : 1.0;

    // Part B: Pure zero-wind diffusive moisture barrier check: a 3,500 m meridional ridge must strongly attenuate
    // cross-ridge diffusive transport into dry eastern interiors relative to a flat control while conserving H2O.
    auto flatBarrierColumns = flatControlColumns;
    auto ridgeBarrierColumns = flatControlColumns;
    std::vector<double> westernSourceEvaporation(cellCount, 0.0);
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const auto& direction = grid.cellDirections[cellIndex];
        const double eastLongitude = eastLongitudeDegrees(direction);
        const bool isWesternOcean = eastLongitude < -15.0;
        const double uniformTemperature = 288.0;
        flatBarrierColumns.surfaceTemperatureKelvin[cellIndex] = uniformTemperature;
        ridgeBarrierColumns.surfaceTemperatureKelvin[cellIndex] = uniformTemperature;
        if (isWesternOcean) {
            flatBarrierColumns.elevationMeters[cellIndex] = -3000.0;
            ridgeBarrierColumns.elevationMeters[cellIndex] = -3000.0;
            flatBarrierColumns.waterMassKilograms[cellIndex] =
                3000.0 * grid.cellAreasSquareMeters[cellIndex] * waterDensity;
            ridgeBarrierColumns.waterMassKilograms[cellIndex] =
                3000.0 * grid.cellAreasSquareMeters[cellIndex] * waterDensity;
            westernSourceEvaporation[cellIndex] = 3.5e-5;
        } else {
            flatBarrierColumns.elevationMeters[cellIndex] = 200.0;
            flatBarrierColumns.waterMassKilograms[cellIndex] = 0.0;
            ridgeBarrierColumns.waterMassKilograms[cellIndex] = 0.0;
            const double barrierElevation =
                200.0 + 3300.0 * std::exp(-0.5 * (eastLongitude / 4.5) * (eastLongitude / 4.5));
            ridgeBarrierColumns.elevationMeters[cellIndex] = barrierElevation;
        }
    }
    columnClimate::TwoDimensionalSurfaceWindField zeroWind{};
    zeroWind.meanSurfaceTemperatureKelvin = 288.0;
    zeroWind.windEastMetersPerSecond.assign(cellCount, 0.0);
    zeroWind.windNorthMetersPerSecond.assign(cellCount, 0.0);
    zeroWind.windSpeedTenMetersPerSecond.assign(cellCount, 0.0);

    const auto flatDiffusionMoisture = columnClimate::evaluateAdvectiveMoistureTransport(
        flatBarrierColumns, zeroWind, flatBarrierColumns.elevationMeters, fullMask, westernSourceEvaporation,
        &workQueue);
    const auto ridgeDiffusionMoisture = columnClimate::evaluateAdvectiveMoistureTransport(
        ridgeBarrierColumns, zeroWind, ridgeBarrierColumns.elevationMeters, fullMask, westernSourceEvaporation,
        &workQueue);

    double flatEastInteriorWaterSum = 0.0;
    double ridgeEastInteriorWaterSum = 0.0;
    std::uint32_t eastInteriorCount = 0U;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const auto& direction = grid.cellDirections[cellIndex];
        const double eastLongitude = eastLongitudeDegrees(direction);
        const double absoluteLatitude = std::abs(latitudeDegrees(direction));
        if (eastLongitude >= 12.0 && eastLongitude <= 45.0 && absoluteLatitude <= 45.0) {
            flatEastInteriorWaterSum += flatDiffusionMoisture.columnPrecipitableWaterKilogramsPerSquareMeter[cellIndex];
            ridgeEastInteriorWaterSum +=
                ridgeDiffusionMoisture.columnPrecipitableWaterKilogramsPerSquareMeter[cellIndex];
            ++eastInteriorCount;
        }
    }
    const double barrierDiffusionRetentionRatio =
        flatEastInteriorWaterSum > 0.0 ? (ridgeEastInteriorWaterSum / flatEastInteriorWaterSum) : 1.0;
    const bool threeKilometerParity = mountainMoistureSingle.columnPrecipitableWaterKilogramsPerSquareMeter ==
                                          mountainMoistureMulti.columnPrecipitableWaterKilogramsPerSquareMeter &&
                                      mountainMoistureSingle.grossPrecipitationRateKilogramsPerSquareMeterPerSecond ==
                                          mountainMoistureMulti.grossPrecipitationRateKilogramsPerSquareMeterPerSecond;

    if (currentTest.verbose) {
        std::printf("  [columnClimate-3km-barrier] windward/leeward=%.2fx plainsW=%.2fx barrierDiffRatio=%.3f "
                    "3kmErr=%.3e barrierErr=%.3e\n",
                    threeKilometerWindwardToLeewardRatio, threeKilometerPlainsWaterRatio,
                    barrierDiffusionRetentionRatio, mountainMoistureSingle.relativeMassConservationError,
                    ridgeDiffusionMoisture.relativeMassConservationError);
    }
    requireSimulationCondition(
        failures,
        threeKilometerParity && windwardCount >= 4U && leewardCount >= 4U && downwindPlainsCount >= 6U &&
            eastInteriorCount >= 6U && threeKilometerWindwardToLeewardRatio > 3.0 &&
            threeKilometerPlainsWaterRatio < 0.85 && barrierDiffusionRetentionRatio < 0.65 &&
            mountainMoistureSingle.relativeMassConservationError < 1.0e-13 &&
            ridgeDiffusionMoisture.relativeMassConservationError < 1.0e-13,
        "Realistic 3 km cordillera produces crisp rain shadow (> 3.0x windward/leeward), topographic barrier "
        "attenuates zero-wind cross-ridge moisture diffusion (< 0.65x flat control), and both conserve H2O (< 1e-13) "
        "with 1T == 4T parity");
}

} // namespace moistureTests

inline void verifyColumnClimateMoisture(int& failures) {
    moistureTests::checkDivergentWindConservationAndPositivity(failures);
    moistureTests::checkContinentalOrographicRainShadow(failures);
    moistureTests::checkRealisticThreeKilometerRainShadowAndBarrierDiffusion(failures);
    moistureTests::checkSubtropicalEastWestCoastalContrast(failures);
    moistureTests::checkUniformInsolationControlAndBitwiseParity(failures);
}

} // namespace derivean::simulation::test
