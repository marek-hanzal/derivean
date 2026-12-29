// Cohesive Milestone 3B2 coupled 2D lateral heat transport, exact energy conservation, maritime/boundary-current
// contrast, elevation lapse cooling, Mars/Venus pressure scaling, terrestrial snow albedo, thin-crust geothermal
// regularization, and polar sea-ice coupling test suite (964 lines).
#pragma once

#include "SimulationTestSupport.hpp"

#include "chronology/constant/JulianTime.hpp"
#include "column-atmosphere/fn/AtmosphericRadiativeTransfer.hpp"
#include "column-atmosphere/fn/ColumnAtmosphereSurfaceCoupling.hpp"
#include "column-atmosphere/fn/VolatileSaturationLaws.hpp"
#include "column-climate/constant/ColumnClimateConstants.hpp"
#include "column-climate/fn/EffectiveClimateGeothermalCoupling.hpp"
#include "column-climate/fn/EvaluateLateralClimateHeatTransport.hpp"
#include "column-climate/fn/EvaluatePlanetaryOceanCirculation.hpp"
#include "column-climate/fn/EvaluateTwoDimensionalSurfaceWind.hpp"
#include "column-hydrosphere/fn/ComputeColumnSurfaceBondAlbedo.hpp"
#include "column-hydrosphere/fn/EvaluateColumnSeaIce.hpp"
#include "column-thermal/fn/EvolveColumnThermal.hpp"
#include "column-thermal/fn/RadiativeEquilibrium.hpp"
#include "planet-chronology/constant/PlanetGenerationTime.hpp"
#include "planet-columns/SeedPlanetColumnStratigraphyTestHelper.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/ColumnCrustProperties.hpp"
#include "planet-columns/fn/ColumnEnthalpy.hpp"
#include "planet-columns/fn/PlanetColumnBalance.hpp"
#include "planet-columns/fn/SyncPlanetColumnStratigraphy.hpp"
#include "planet-evolution/fn/InitializePlanetEvolution.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <limits>
#include <numbers>
#include <vector>

namespace derivean::simulation::test::columnClimateHeatDetail {

[[nodiscard]] inline double computeEastLongitudeDegrees(const core::Vector3Double& direction) noexcept {
    return std::atan2(-direction.coordinateZ, direction.coordinateX) * (180.0 / std::numbers::pi);
}

[[nodiscard]] inline double computeLatitudeDegrees(const core::Vector3Double& direction) noexcept {
    return std::asin(std::clamp(direction.coordinateY, -1.0, 1.0)) * (180.0 / std::numbers::pi);
}

inline void resetSolidThermalColumnsAtTemperature(planetColumns::PlanetColumns& columns,
                                                  double initialTemperatureKelvin) {
    const std::uint32_t cellCount = columns.columnCount();
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        columns.surfaceTemperatureKelvin[cellIndex] = initialTemperatureKelvin;
        columns.crustTemperatureKelvin[cellIndex] = initialTemperatureKelvin;
        columns.mantleTemperatureKelvin[cellIndex] = 1550.0;
        columns.lithosphereThicknessMeters[cellIndex] = 85'000.0;
        columns.surfaceLiquidFraction[cellIndex] = 0.0;
        columns.surfaceIceFraction[cellIndex] = 0.0;
        columns.surfaceIceMassKilograms[cellIndex] = 0.0;
        const auto bulk = planetColumns::computeColumnCrustBulkProperties(columns, cellIndex);
        columns.crustInternalEnergyJoules[cellIndex] =
            bulk.totalMassKilograms * planetColumns::crustSpecificEnthalpyJoulesPerKilogram(
                                          initialTemperatureKelvin, bulk.felsicMassFraction, bulk.ironMassFraction);
        columns.mantleInternalEnergyJoules[cellIndex] =
            columns.mantleMassKilograms[cellIndex] * planetColumns::mantleSpecificEnthalpyJoulesPerKilogram(1550.0);
    }
}

inline void configureEarthOneBarAtmosphere(planetColumns::PlanetColumns& columns, double surfaceTemperatureKelvin,
                                           double nitrogenPressurePascals, double carbonDioxidePressurePascals,
                                           double condensedWaterMassKilograms) {
    const auto surface = columnAtmosphere::summarizeGlobalSurfaceColumns(columns, nullptr);
    const double area = surface.totalSurfaceAreaSquareMeters;
    const double gravity = columns.parameters.surfaceGravityMetersPerSecondSquared;
    columns.atmosphere = {};
    columns.atmosphere.atmosphericNitrogenMassKilograms = nitrogenPressurePascals * (area / gravity);
    columns.atmosphere.atmosphericCarbonDioxideMassKilograms = carbonDioxidePressurePascals * (area / gravity);
    columns.atmosphere.condensedSurfaceWaterMassKilograms = condensedWaterMassKilograms;
    columnAtmosphere::refreshDerivedAtmosphereState(columns.atmosphere, gravity, area, surfaceTemperatureKelvin,
                                                    surface.meanBareBondAlbedo,
                                                    surface.totalSpatialSurfaceWaterMassKilograms);
    const auto balance = planetColumns::computePlanetColumnBalance(columns);
    columns.atmosphere.volatileAndAtmosphereInternalEnergyJoules =
        columnAtmosphere::computeVolatileReservoirTargetEnergyJoules(
            columns.atmosphere, surfaceTemperatureKelvin, balance.meanMantleTemperatureKelvin,
            balance.waterMassKilograms, balance.surfaceIceMassKilograms);
}

[[nodiscard]] inline std::expected<planetColumns::PlanetColumns, std::string> buildCoupledHeatPlanet(
    std::uint32_t subdivisionLevel, bool enableAtmosphere, bool uniformInsolationControl) {
    planetColumns::PlanetParameters parameters{};
    parameters.seed = 42U;
    parameters.subdivisionLevel = subdivisionLevel;
    parameters.enableAtmosphere = enableAtmosphere;
    parameters.enableBolideBombardment = false;
    parameters.uniformInsolationControl = uniformInsolationControl;
    auto initialized = planetEvolution::initializePlanetColumns(parameters);
    if (!initialized) {
        return std::unexpected(initialized.error());
    }
    auto columns = std::move(*initialized);
    resetSolidThermalColumnsAtTemperature(columns, 288.0);
    return columns;
}

inline void checkHeterogeneousEarthConservationContrastLapseAndParity(int& failures) {
    auto built = buildCoupledHeatPlanet(3U, true, false);
    requireSimulationCondition(failures, built.has_value(), "Coupled WP2 L3 continent+ocean planet initializes");
    if (!built) {
        return;
    }
    auto columns = std::move(*built);
    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();
    constexpr double waterDensity = planetColumns::referenceWaterDensityKilogramsPerCubicMeter;

    // Earth-proportioned planet (~70% ocean in longitude [-125 deg, +125 deg], 4,000 m deep; ~30% felsic continent
    // outside |lon| > 125 deg) with a 4,000 m tropical plateau at lon >= 145, |lat| <= 16 and same-latitude lowland
    // control at lon <= -145, |lat| <= 16.
    std::vector<std::uint32_t> plateauCells;
    std::vector<std::uint32_t> sameLatitudeLowlandCells;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const auto& direction = grid.cellDirections[cellIndex];
        const double absoluteLatitudeDegrees = std::abs(computeLatitudeDegrees(direction));
        const double longitudeDegrees = computeEastLongitudeDegrees(direction);
        const double area = grid.cellAreasSquareMeters[cellIndex];
        if (std::abs(longitudeDegrees) <= 125.0) {
            columns.elevationMeters[cellIndex] = -4000.0;
            columns.waterMassKilograms[cellIndex] = 4000.0 * area * waterDensity;
        } else {
            columns.waterMassKilograms[cellIndex] = 0.0;
            columns.felsicMassKilograms[cellIndex] =
                30'000.0 * planetColumns::referenceFelsicDensityKilogramsPerCubicMeter * area;
            columns.basaltMassKilograms[cellIndex] =
                5'000.0 * planetColumns::referenceBasaltDensityKilogramsPerCubicMeter * area;
            const bool onPlateau = absoluteLatitudeDegrees <= 16.0 && longitudeDegrees >= 145.0;
            columns.elevationMeters[cellIndex] = onPlateau ? 4000.0 : 200.0;
            if (onPlateau) {
                plateauCells.push_back(cellIndex);
            } else if (absoluteLatitudeDegrees <= 16.0 && longitudeDegrees <= -145.0) {
                sameLatitudeLowlandCells.push_back(cellIndex);
            }
        }
    }
    planetColumns::seedPlanetStratigraphyFromBulkScalars(columns);
    resetSolidThermalColumnsAtTemperature(columns, 288.0);
    // Exact 1-bar modern Earth atmosphere (~100 kPa N2 + 400 ppm molar CO2 ~ 64 Pa).
    configureEarthOneBarAtmosphere(columns, 288.0, 100'000.0, 64.0, 0.0);

    // Direct EBM diagnostic check: verify exact skew-symmetric edge flux conservation (< 1e-14 relative).
    const double presentEpochSeconds = static_cast<double>(chronology::planetGenerationEnd.epochSeconds);
    core::WorkQueue workQueue(4U);
    const auto windField = columnClimate::evaluateTwoDimensionalSurfaceWind(columns, presentEpochSeconds, &workQueue);
    const auto oceanField = columnClimate::evaluatePlanetaryOceanCirculation(columns, windField, &workQueue);
    std::vector<double> latitudeFactors(cellCount, 1.0);
    double solidAngleSum = 0.0;
    double factorSum = 0.0;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double factor =
            columnThermal::annualMeanLatitudeInsolationFactor(grid.cellDirections[cellIndex].coordinateY);
        latitudeFactors[cellIndex] = factor;
        solidAngleSum += grid.cellSolidAnglesSteradians[cellIndex];
        factorSum += grid.cellSolidAnglesSteradians[cellIndex] * factor;
    }
    for (double& factor : latitudeFactors) {
        factor *= solidAngleSum / factorSum;
    }
    const auto radiativeProperties = columnAtmosphere::evaluateAtmosphericRadiativeProperties(
        columns.atmosphere, columns.parameters.surfaceGravityMetersPerSecondSquared, 288.0, 0.08, 1.0e21);
    const columnClimate::LateralClimateHeatTransportInputs heatInputs{
        .solarConstantWattsPerSquareMeter = columns.parameters.presentSolarConstantWattsPerSquareMeter,
        .baseGreenhouseBlanketingFactor = radiativeProperties.greenhouseBlanketingFactor,
        .atmosphericInfraredOpticalDepth = radiativeProperties.infraredOpticalDepth,
        .atmosphericShortwaveAlbedo = radiativeProperties.atmosphericShortwaveAlbedo,
        .meanBareBondAlbedo = 0.08,
        .globalEffectiveBondAlbedo = radiativeProperties.effectiveBondAlbedo,
        .meanSurfaceTemperatureKelvin = 288.0,
        .totalSpatialSurfaceWaterMassKilograms = 1.0e21,
        .latitudeInsolationFactors = latitudeFactors,
        .atmosphereActive = true,
    };
    const auto forcingSingle =
        columnClimate::evaluateLateralClimateHeatTransport(columns, windField, oceanField, heatInputs, nullptr);
    const auto forcingMulti =
        columnClimate::evaluateLateralClimateHeatTransport(columns, windField, oceanField, heatInputs, &workQueue);

    double totalAbsoluteLateralPowerWatts = 0.0;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        totalAbsoluteLateralPowerWatts += grid.cellAreasSquareMeters[cellIndex] *
                                          std::abs(forcingSingle.lateralHeatFluxWattsPerSquareMeter[cellIndex]);
    }
    const double relativeEdgeFluxResidual =
        totalAbsoluteLateralPowerWatts > 0.0
            ? (std::abs(forcingSingle.edgeHeatFluxCheckResidualWatts) / totalAbsoluteLateralPowerWatts)
            : 1.0;

    // Run full multi-substep thermal evolution on 1T and 4T and verify exact VerifyPlanetColumnStep conservation &
    // bitwise 1T == 4T parity.
    auto singleThreadColumns = columns;
    auto multiThreadColumns = columns;
    const auto beforeBalance = planetColumns::computePlanetColumnBalance(singleThreadColumns);
    const time::PhysicalInterval thermalInterval{
        .beginSeconds = time::ExactSeconds{static_cast<std::int64_t>(chronology::planetGenerationEnd.epochSeconds)},
        .durationSeconds = time::ExactSeconds{static_cast<std::int64_t>(2.0e6 * chronology::secondsPerJulianYear)},
    };
    const auto singleStatus = columnThermal::evolveColumnThermal(singleThreadColumns, thermalInterval, {}, nullptr);
    const auto multiStatus = columnThermal::evolveColumnThermal(multiThreadColumns, thermalInterval, {}, &workQueue);
    const auto verifiedStep = planetColumns::verifyPlanetColumnStep(columns, singleThreadColumns, &workQueue);
    const auto afterBalance = planetColumns::computePlanetColumnBalance(singleThreadColumns, &workQueue);

    // Compute exact step energy residual relative to step exchange to confirm < 1e-13.
    const double energyChange = afterBalance.totalInternalEnergyJoules - beforeBalance.totalInternalEnergyJoules;
    const double radiogenicInput =
        (afterBalance.cumulativeRadiogenicHeatJoules - beforeBalance.cumulativeRadiogenicHeatJoules) +
        (afterBalance.cumulativeRadiogenicHeatCompensationJoules -
         beforeBalance.cumulativeRadiogenicHeatCompensationJoules);
    const double solarInput =
        (afterBalance.cumulativeSolarInputEnergyJoules - beforeBalance.cumulativeSolarInputEnergyJoules) +
        (afterBalance.cumulativeSolarInputEnergyCompensationJoules -
         beforeBalance.cumulativeSolarInputEnergyCompensationJoules);
    const double radiatedOutput =
        (afterBalance.cumulativeRadiatedEnergyJoules - beforeBalance.cumulativeRadiatedEnergyJoules) +
        (afterBalance.cumulativeRadiatedEnergyCompensationJoules -
         beforeBalance.cumulativeRadiatedEnergyCompensationJoules);
    const double expectedEnergyChange = radiogenicInput + solarInput - radiatedOutput;
    const double energyScale = std::max({std::abs(beforeBalance.totalInternalEnergyJoules),
                                         std::abs(afterBalance.totalInternalEnergyJoules), std::abs(solarInput), 1.0});
    const double relativeStepEnergyError = std::abs(energyChange - expectedEnergyChange) / energyScale;

    // Measure same-latitude coastal thermal contrasts:
    // 1. Mid-latitude (42..58 deg) warm maritime North-Atlantic-Drift ocean + downwind continental west coast
    //    (Europe analog, lon [32, 78]) vs cold subpolar western-boundary ocean + upwind continental east coast
    //    (Labrador analog, lon [-78, -32]).
    // 2. Subtropical (12..32 deg) warm poleward western boundary current (Gulf Stream / Kuroshio analog, lon [-125,
    //    -100]) vs cold equatorward eastern boundary current (Canary/California analog, lon [100, 125]).
    double warmMaritimeSum = 0.0;
    std::uint32_t warmMaritimeCount = 0U;
    double coldSubpolarCoastSum = 0.0;
    std::uint32_t coldSubpolarCoastCount = 0U;
    double warmMaritimeLandSum = 0.0;
    std::uint32_t warmMaritimeLandCount = 0U;
    double coldContinentalCoastSum = 0.0;
    std::uint32_t coldContinentalCoastCount = 0U;
    double subtropicalWesternOceanSum = 0.0;
    std::uint32_t subtropicalWesternOceanCount = 0U;
    double subtropicalEasternOceanSum = 0.0;
    std::uint32_t subtropicalEasternOceanCount = 0U;

    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double absoluteLatitude = std::abs(computeLatitudeDegrees(grid.cellDirections[cellIndex]));
        const double longitudeDegrees = computeEastLongitudeDegrees(grid.cellDirections[cellIndex]);
        const double temperature = singleThreadColumns.surfaceTemperatureKelvin[cellIndex];
        if (absoluteLatitude >= 42.0 && absoluteLatitude <= 58.0) {
            if (longitudeDegrees >= 100.0 && longitudeDegrees <= 150.0) {
                warmMaritimeSum += temperature;
                ++warmMaritimeCount;
                if (longitudeDegrees > 125.0) {
                    warmMaritimeLandSum += temperature;
                    ++warmMaritimeLandCount;
                }
            } else if (longitudeDegrees >= -150.0 && longitudeDegrees <= -100.0) {
                coldSubpolarCoastSum += temperature;
                ++coldSubpolarCoastCount;
                if (longitudeDegrees < -125.0) {
                    coldContinentalCoastSum += temperature;
                    ++coldContinentalCoastCount;
                }
            }
        }
        if (absoluteLatitude >= 12.0 && absoluteLatitude <= 32.0) {
            if (longitudeDegrees >= -125.0 && longitudeDegrees <= -100.0) {
                subtropicalWesternOceanSum += temperature;
                ++subtropicalWesternOceanCount;
            } else if (longitudeDegrees >= 100.0 && longitudeDegrees <= 125.0) {
                subtropicalEasternOceanSum += temperature;
                ++subtropicalEasternOceanCount;
            }
        }
    }
    const double warmMaritimeMean =
        warmMaritimeCount > 0U ? (warmMaritimeSum / static_cast<double>(warmMaritimeCount)) : 0.0;
    const double coldSubpolarCoastMean =
        coldSubpolarCoastCount > 0U ? (coldSubpolarCoastSum / static_cast<double>(coldSubpolarCoastCount)) : 0.0;
    const double warmMaritimeLandMean =
        warmMaritimeLandCount > 0U ? (warmMaritimeLandSum / static_cast<double>(warmMaritimeLandCount)) : 0.0;
    const double coldContinentalCoastMean =
        coldContinentalCoastCount > 0U ? (coldContinentalCoastSum / static_cast<double>(coldContinentalCoastCount))
                                       : 0.0;
    const double subtropicalWesternOceanMean =
        subtropicalWesternOceanCount > 0U
            ? (subtropicalWesternOceanSum / static_cast<double>(subtropicalWesternOceanCount))
            : 0.0;
    const double subtropicalEasternOceanMean =
        subtropicalEasternOceanCount > 0U
            ? (subtropicalEasternOceanSum / static_cast<double>(subtropicalEasternOceanCount))
            : 0.0;
    const double maritimeCoastalContrastKelvin = warmMaritimeMean - coldSubpolarCoastMean;
    const double maritimeLandContrastKelvin = warmMaritimeLandMean - coldContinentalCoastMean;
    const double subtropicalOceanContrastKelvin = subtropicalWesternOceanMean - subtropicalEasternOceanMean;

    // Measure 4,000 m plateau lapse cooling vs same-latitude 200 m lowland (3,800 m elevation difference).
    double plateauTemperatureSum = 0.0;
    for (std::uint32_t cellIndex : plateauCells) {
        plateauTemperatureSum += singleThreadColumns.surfaceTemperatureKelvin[cellIndex];
    }
    double lowlandTemperatureSum = 0.0;
    for (std::uint32_t cellIndex : sameLatitudeLowlandCells) {
        lowlandTemperatureSum += singleThreadColumns.surfaceTemperatureKelvin[cellIndex];
    }
    const double plateauMeanTemperature =
        !plateauCells.empty() ? (plateauTemperatureSum / static_cast<double>(plateauCells.size())) : 0.0;
    const double lowlandMeanTemperature =
        !sameLatitudeLowlandCells.empty()
            ? (lowlandTemperatureSum / static_cast<double>(sameLatitudeLowlandCells.size()))
            : 0.0;
    const double plateauCoolingKelvin = lowlandMeanTemperature - plateauMeanTemperature;

    const auto bitwiseVectorEqual = [](const std::vector<double>& left, const std::vector<double>& right) noexcept {
        return left.size() == right.size() &&
               (left.empty() || std::memcmp(left.data(), right.data(), left.size() * sizeof(double)) == 0);
    };
    const bool bitwiseParity =
        forcingSingle.lateralHeatFluxWattsPerSquareMeter == forcingMulti.lateralHeatFluxWattsPerSquareMeter &&
        forcingSingle.localGreenhouseFactor == forcingMulti.localGreenhouseFactor &&
        forcingSingle.elevationLapseCoolingKelvin == forcingMulti.elevationLapseCoolingKelvin &&
        forcingSingle.terrestrialSnowCoverFraction == forcingMulti.terrestrialSnowCoverFraction &&
        forcingSingle.oceanBasalHeatFluxWattsPerSquareMeter == forcingMulti.oceanBasalHeatFluxWattsPerSquareMeter &&
        std::bit_cast<std::uint64_t>(forcingSingle.edgeHeatFluxCheckResidualWatts) ==
            std::bit_cast<std::uint64_t>(forcingMulti.edgeHeatFluxCheckResidualWatts) &&
        bitwiseVectorEqual(singleThreadColumns.surfaceTemperatureKelvin, multiThreadColumns.surfaceTemperatureKelvin) &&
        bitwiseVectorEqual(singleThreadColumns.crustInternalEnergyJoules,
                           multiThreadColumns.crustInternalEnergyJoules) &&
        bitwiseVectorEqual(singleThreadColumns.mantleInternalEnergyJoules,
                           multiThreadColumns.mantleInternalEnergyJoules) &&
        bitwiseVectorEqual(singleThreadColumns.surfaceHeatFluxWattsPerSquareMeter,
                           multiThreadColumns.surfaceHeatFluxWattsPerSquareMeter);

    const auto postWindField =
        columnClimate::evaluateTwoDimensionalSurfaceWind(singleThreadColumns, presentEpochSeconds, &workQueue);
    const auto postOceanField =
        columnClimate::evaluatePlanetaryOceanCirculation(singleThreadColumns, postWindField, &workQueue);
    const auto postForcing = columnClimate::evaluateLateralClimateHeatTransport(singleThreadColumns, postWindField,
                                                                                postOceanField, heatInputs, &workQueue);
    double subtropicalWesternBasalFluxSum = 0.0;
    double subtropicalEasternBasalFluxSum = 0.0;
    std::uint32_t subtropicalWesternBasalCount = 0U;
    std::uint32_t subtropicalEasternBasalCount = 0U;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double absoluteLatitude = std::abs(computeLatitudeDegrees(grid.cellDirections[cellIndex]));
        const double longitudeDegrees = computeEastLongitudeDegrees(grid.cellDirections[cellIndex]);
        if (absoluteLatitude >= 22.0 && absoluteLatitude <= 42.0) {
            if (longitudeDegrees >= -125.0 && longitudeDegrees <= -100.0) {
                subtropicalWesternBasalFluxSum += postForcing.oceanBasalHeatFluxWattsPerSquareMeter[cellIndex];
                ++subtropicalWesternBasalCount;
            } else if (longitudeDegrees >= 100.0 && longitudeDegrees <= 125.0) {
                subtropicalEasternBasalFluxSum += postForcing.oceanBasalHeatFluxWattsPerSquareMeter[cellIndex];
                ++subtropicalEasternBasalCount;
            }
        }
    }
    const double subtropicalWesternBasalFlux =
        subtropicalWesternBasalCount > 0U
            ? (subtropicalWesternBasalFluxSum / static_cast<double>(subtropicalWesternBasalCount))
            : 0.0;
    const double subtropicalEasternBasalFlux =
        subtropicalEasternBasalCount > 0U
            ? (subtropicalEasternBasalFluxSum / static_cast<double>(subtropicalEasternBasalCount))
            : 0.0;

    // Also verify Ekman coastal upwelling explicitly cools eastern-boundary upwelling cells while conserving exact
    // global zero-sum energy (< 1e-14).
    auto upwellingOceanField = postOceanField;
    double signedUpwellingVolumeCheck = 0.0;
    double totalDownwellingArea = 0.0;
    std::vector<std::uint32_t> easternUpwellingCells;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        if (upwellingOceanField.activeOceanMask[cellIndex] == 0U) {
            continue;
        }
        const double absoluteLatitude = std::abs(computeLatitudeDegrees(grid.cellDirections[cellIndex]));
        const double longitudeDegrees = computeEastLongitudeDegrees(grid.cellDirections[cellIndex]);
        if (absoluteLatitude >= 15.0 && absoluteLatitude <= 35.0 && longitudeDegrees >= 100.0 &&
            longitudeDegrees <= 125.0) {
            upwellingOceanField.ekmanUpwellingVelocityMetersPerSecond[cellIndex] = 2.5e-6;
            signedUpwellingVolumeCheck += grid.cellAreasSquareMeters[cellIndex] * 2.5e-6;
            easternUpwellingCells.push_back(cellIndex);
        } else {
            upwellingOceanField.ekmanUpwellingVelocityMetersPerSecond[cellIndex] = 0.0;
            totalDownwellingArea += grid.cellAreasSquareMeters[cellIndex];
        }
    }
    if (totalDownwellingArea > 0.0 && signedUpwellingVolumeCheck > 0.0) {
        const double compensatingDownwellingVelocity = -signedUpwellingVolumeCheck / totalDownwellingArea;
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            if (upwellingOceanField.activeOceanMask[cellIndex] != 0U &&
                upwellingOceanField.ekmanUpwellingVelocityMetersPerSecond[cellIndex] == 0.0) {
                upwellingOceanField.ekmanUpwellingVelocityMetersPerSecond[cellIndex] = compensatingDownwellingVelocity;
            }
        }
    }
    auto zeroUpwellingOceanField = postOceanField;
    std::fill(zeroUpwellingOceanField.ekmanUpwellingVelocityMetersPerSecond.begin(),
              zeroUpwellingOceanField.ekmanUpwellingVelocityMetersPerSecond.end(), 0.0);
    const auto withUpwellingForcing = columnClimate::evaluateLateralClimateHeatTransport(
        singleThreadColumns, postWindField, upwellingOceanField, heatInputs, &workQueue);
    const auto withoutUpwellingForcing = columnClimate::evaluateLateralClimateHeatTransport(
        singleThreadColumns, postWindField, zeroUpwellingOceanField, heatInputs, &workQueue);
    double easternUpwellingHeatDeltaSum = 0.0;
    for (std::uint32_t cellIndex : easternUpwellingCells) {
        easternUpwellingHeatDeltaSum += withUpwellingForcing.lateralHeatFluxWattsPerSquareMeter[cellIndex] -
                                        withoutUpwellingForcing.lateralHeatFluxWattsPerSquareMeter[cellIndex];
    }
    const double meanEasternUpwellingCoolingFlux =
        !easternUpwellingCells.empty()
            ? (easternUpwellingHeatDeltaSum / static_cast<double>(easternUpwellingCells.size()))
            : 0.0;
    double upwellingTotalAbsolutePower = 0.0;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        upwellingTotalAbsolutePower += grid.cellAreasSquareMeters[cellIndex] *
                                       std::abs(withUpwellingForcing.lateralHeatFluxWattsPerSquareMeter[cellIndex]);
    }
    const double upwellingRelativeResidual =
        upwellingTotalAbsolutePower > 0.0
            ? (std::abs(withUpwellingForcing.edgeHeatFluxCheckResidualWatts) / upwellingTotalAbsolutePower)
            : 1.0;

    double maximumLandSnowCover = 0.0;
    double maximumOceanSnowCover = 0.0;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        if (columns.waterMassKilograms[cellIndex] > 0.0) {
            maximumOceanSnowCover =
                std::max(maximumOceanSnowCover, postForcing.terrestrialSnowCoverFraction[cellIndex]);
        } else {
            maximumLandSnowCover = std::max(maximumLandSnowCover, postForcing.terrestrialSnowCoverFraction[cellIndex]);
        }
    }

    double plateauLapseSum = 0.0;
    for (std::uint32_t cellIndex : plateauCells) {
        plateauLapseSum += postForcing.elevationLapseCoolingKelvin[cellIndex];
    }
    const double plateauMeanLapseDelta =
        !plateauCells.empty() ? (plateauLapseSum / static_cast<double>(plateauCells.size())) : 0.0;

    // Pure dry 4,000 m plateau lapse control (zero ocean/snow -> pure elevation lapse cooling without snow albedo).
    auto dryPlateauColumns = columns;
    std::fill(dryPlateauColumns.waterMassKilograms.begin(), dryPlateauColumns.waterMassKilograms.end(), 0.0);
    resetSolidThermalColumnsAtTemperature(dryPlateauColumns, 288.0);
    configureEarthOneBarAtmosphere(dryPlateauColumns, 288.0, 100'000.0, 4000.0, 0.0);
    const auto beforeDryPlateau = dryPlateauColumns;
    const auto dryPlateauStatus =
        columnThermal::evolveColumnThermal(dryPlateauColumns, thermalInterval, {}, &workQueue);
    const auto dryPlateauVerified =
        planetColumns::verifyPlanetColumnStep(beforeDryPlateau, dryPlateauColumns, &workQueue);
    double dryPlateauSum = 0.0;
    for (std::uint32_t cellIndex : plateauCells) {
        dryPlateauSum += dryPlateauColumns.surfaceTemperatureKelvin[cellIndex];
    }
    double dryLowlandSum = 0.0;
    for (std::uint32_t cellIndex : sameLatitudeLowlandCells) {
        dryLowlandSum += dryPlateauColumns.surfaceTemperatureKelvin[cellIndex];
    }
    const double dryPlateauCoolingKelvin =
        (!sameLatitudeLowlandCells.empty() ? dryLowlandSum / static_cast<double>(sameLatitudeLowlandCells.size())
                                           : 0.0) -
        (!plateauCells.empty() ? dryPlateauSum / static_cast<double>(plateauCells.size()) : 0.0);

    if (currentTest.verbose) {
        std::printf(
            "  [columnClimate-heat] meanT=%.2f K peakSv=%.2f edgeRes=%.3e stepEnergyErr=%.3e | "
            "maritimeContrast=%.2f K (land=%.2f K) | subWbc=%.2f(Qb=%.1f) subEbc=%.2f(Qb=%.1f) dT=%.2f K | "
            "upwCool=%.2f W/m^2 (res=%.3e) | plateauLapse=%.2f K wetCool=%.2f K dryCool=%.2f K | landSnow=%.2f\n",
            afterBalance.meanSurfaceTemperatureKelvin, postOceanField.peakGyreTransportSverdrups,
            relativeEdgeFluxResidual, relativeStepEnergyError, maritimeCoastalContrastKelvin,
            maritimeLandContrastKelvin, subtropicalWesternOceanMean, subtropicalWesternBasalFlux,
            subtropicalEasternOceanMean, subtropicalEasternBasalFlux, subtropicalOceanContrastKelvin,
            meanEasternUpwellingCoolingFlux, upwellingRelativeResidual, plateauMeanLapseDelta, plateauCoolingKelvin,
            dryPlateauCoolingKelvin, maximumLandSnowCover);
    }

    requireSimulationCondition(
        failures,
        singleStatus.has_value() && multiStatus.has_value() && verifiedStep.has_value() && bitwiseParity &&
            relativeEdgeFluxResidual < 1.0e-14 && relativeStepEnergyError < 1.0e-13 &&
            afterBalance.meanSurfaceTemperatureKelvin > 278.0 && afterBalance.meanSurfaceTemperatureKelvin < 296.0 &&
            maximumLandSnowCover > 0.5 && maximumOceanSnowCover == 0.0,
        "Coupled 2D ocean+atmosphere lateral heat transport conserves global energy (< 1e-13 step, < 1e-14 edge "
        "flux), maintains temperate Earth mean temperature without Snowball runaway, activates snow only on cold "
        "subaerial land, and preserves 1T == 4T parity");
    requireSimulationCondition(
        failures,
        warmMaritimeCount >= 4U && coldSubpolarCoastCount >= 4U && maritimeCoastalContrastKelvin >= 5.0 &&
            maritimeLandContrastKelvin >= 5.0 && subtropicalOceanContrastKelvin >= 3.0 &&
            subtropicalWesternBasalFlux > 2.0 * subtropicalEasternBasalFlux && meanEasternUpwellingCoolingFlux < -3.0 &&
            upwellingRelativeResidual < 1.0e-14,
        "Same-latitude warm maritime ocean + downwind west coast stays >= 5 K warmer than cold subpolar boundary + "
        "upwind coast, subtropical WBC warms ocean and boosts basal heat flux > 2x above EBC, and Ekman upwelling "
        "cools eastern-boundary ocean while conserving exact zero-sum energy (< 1e-14)");
    requireSimulationCondition(
        failures,
        plateauCells.size() >= 4U && sameLatitudeLowlandCells.size() >= 4U && dryPlateauStatus.has_value() &&
            dryPlateauVerified.has_value() && plateauMeanLapseDelta >= 18.0 && plateauMeanLapseDelta <= 28.0 &&
            dryPlateauCoolingKelvin >= 18.0 && dryPlateauCoolingKelvin <= 28.0 &&
            plateauCoolingKelvin > plateauMeanLapseDelta,
        "4,000 m continental plateau cools by 18-28 K pure tropospheric lapse rate (snow-amplified on wet Earth) "
        "relative to same-latitude lowland while conserving global energy (< 1e-13)");
}

inline void checkVacuumUniformPressureRegimesAndAsymmetricSeaIce(int& failures) {
    const time::PhysicalInterval shortEquilibration{
        .beginSeconds = time::ExactSeconds{static_cast<std::int64_t>(chronology::planetGenerationEnd.epochSeconds)},
        .durationSeconds = time::ExactSeconds{static_cast<std::int64_t>(2.0e6 * chronology::secondsPerJulianYear)},
    };

    // 1. Vacuum invariance: enableAtmosphere == false -> F_lat == 0, G_i == 1, deltaT_lapse == 0.
    auto vacuumBuilt = buildCoupledHeatPlanet(2U, false, false);
    requireSimulationCondition(failures, vacuumBuilt.has_value(), "Vacuum control planet initializes");
    if (vacuumBuilt) {
        auto& vacuumColumns = *vacuumBuilt;
        vacuumColumns.elevationMeters[0U] = 4500.0;
        const auto vacuumWind = columnClimate::evaluateTwoDimensionalSurfaceWind(vacuumColumns);
        const auto vacuumOcean = columnClimate::evaluatePlanetaryOceanCirculation(vacuumColumns, vacuumWind);
        const columnClimate::LateralClimateHeatTransportInputs vacuumInputs{
            .solarConstantWattsPerSquareMeter = vacuumColumns.parameters.presentSolarConstantWattsPerSquareMeter,
            .baseGreenhouseBlanketingFactor = 1.0,
            .atmosphereActive = false,
        };
        const auto vacuumForcing =
            columnClimate::evaluateLateralClimateHeatTransport(vacuumColumns, vacuumWind, vacuumOcean, vacuumInputs);
        bool allVacuumZero = (vacuumForcing.edgeHeatFluxCheckResidualWatts == 0.0);
        for (std::uint32_t cellIndex = 0U; cellIndex < vacuumColumns.columnCount(); ++cellIndex) {
            allVacuumZero &= (vacuumForcing.lateralHeatFluxWattsPerSquareMeter[cellIndex] == 0.0) &&
                             (vacuumForcing.localGreenhouseFactor[cellIndex] == 1.0) &&
                             (vacuumForcing.elevationLapseCoolingKelvin[cellIndex] == 0.0) &&
                             (vacuumForcing.terrestrialSnowCoverFraction[cellIndex] == 0.0);
        }
        const auto beforeVacuum = vacuumColumns;
        const auto vacuumEvolved = columnThermal::evolveColumnThermal(vacuumColumns, shortEquilibration, {}, nullptr);
        const auto vacuumVerified = planetColumns::verifyPlanetColumnStep(beforeVacuum, vacuumColumns);
        requireSimulationCondition(failures, allVacuumZero && vacuumEvolved.has_value() && vacuumVerified.has_value(),
                                   "Vacuum (enableAtmosphere=false) produces exact 0.0 lateral flux, G_i=1, "
                                   "deltaT_lapse=0, and exact closure");
    }

    // 2. Uniform insolation control on uniform flat sphere: max(T) - min(T) < 1e-11 K.
    auto uniformBuilt = buildCoupledHeatPlanet(2U, true, true);
    requireSimulationCondition(failures, uniformBuilt.has_value(), "Uniform insolation control planet initializes");
    if (uniformBuilt) {
        auto& uniformColumns = *uniformBuilt;
        std::fill(uniformColumns.elevationMeters.begin(), uniformColumns.elevationMeters.end(), 0.0);
        std::fill(uniformColumns.waterMassKilograms.begin(), uniformColumns.waterMassKilograms.end(), 0.0);
        const auto& grid = *uniformColumns.grid;
        for (std::uint32_t cellIndex = 0U; cellIndex < uniformColumns.columnCount(); ++cellIndex) {
            const double area = grid.cellAreasSquareMeters[cellIndex];
            uniformColumns.basaltMassKilograms[cellIndex] =
                7000.0 * planetColumns::referenceBasaltDensityKilogramsPerCubicMeter * area;
            uniformColumns.felsicMassKilograms[cellIndex] = 0.0;
            uniformColumns.surfaceIronMassKilograms[cellIndex] = 0.0;
            uniformColumns.cratonicKeelThicknessMeters[cellIndex] = 0.0;
        }
        planetColumns::seedPlanetStratigraphyFromBulkScalars(uniformColumns);
        resetSolidThermalColumnsAtTemperature(uniformColumns, 288.0);
        configureEarthOneBarAtmosphere(uniformColumns, 288.0, 100'000.0, 40.0, 0.0);
        const auto beforeUniform = uniformColumns;
        const auto uniformEvolved = columnThermal::evolveColumnThermal(uniformColumns, shortEquilibration, {}, nullptr);
        const auto uniformVerified = planetColumns::verifyPlanetColumnStep(beforeUniform, uniformColumns);
        double minimumTemperature = std::numeric_limits<double>::infinity();
        double maximumTemperature = -std::numeric_limits<double>::infinity();
        for (double temperature : uniformColumns.surfaceTemperatureKelvin) {
            minimumTemperature = std::min(minimumTemperature, temperature);
            maximumTemperature = std::max(maximumTemperature, temperature);
        }
        const double uniformSpreadKelvin = maximumTemperature - minimumTemperature;
        if (currentTest.verbose) {
            std::printf("  [columnClimate-uniform] spread=%.3e K meanT=%.2f K\n", uniformSpreadKelvin,
                        0.5 * (minimumTemperature + maximumTemperature));
        }
        requireSimulationCondition(
            failures, uniformEvolved.has_value() && uniformVerified.has_value() && uniformSpreadKelvin < 1.0e-11,
            "uniformInsolationControl=true on a flat uniform sphere preserves exact uniform temperature (< 1e-11 K)");
    }

    // 3. Mars-pressure (600 Pa) weak transport vs Venus-pressure (90 bar) strong isothermal transport contrast.
    auto marsBuilt = buildCoupledHeatPlanet(2U, true, false);
    auto venusBuilt = buildCoupledHeatPlanet(2U, true, false);
    if (marsBuilt && venusBuilt) {
        auto& marsColumns = *marsBuilt;
        auto& venusColumns = *venusBuilt;
        std::fill(marsColumns.elevationMeters.begin(), marsColumns.elevationMeters.end(), 0.0);
        std::fill(venusColumns.elevationMeters.begin(), venusColumns.elevationMeters.end(), 0.0);
        configureEarthOneBarAtmosphere(marsColumns, 250.0, 0.0, 600.0, 0.0);
        configureEarthOneBarAtmosphere(venusColumns, 500.0, 3.0e5, 90.0e5, 0.0);
        const auto marsEvolved = columnThermal::evolveColumnThermal(marsColumns, shortEquilibration, {}, nullptr);
        const auto venusEvolved = columnThermal::evolveColumnThermal(venusColumns, shortEquilibration, {}, nullptr);
        auto measureEquatorToPoleSpread = [](const planetColumns::PlanetColumns& target) {
            double minimumTemperature = std::numeric_limits<double>::infinity();
            double maximumTemperature = -std::numeric_limits<double>::infinity();
            for (double temperature : target.surfaceTemperatureKelvin) {
                minimumTemperature = std::min(minimumTemperature, temperature);
                maximumTemperature = std::max(maximumTemperature, temperature);
            }
            return maximumTemperature - minimumTemperature;
        };
        const double marsSpreadKelvin = measureEquatorToPoleSpread(marsColumns);
        const double venusSpreadKelvin = measureEquatorToPoleSpread(venusColumns);
        if (currentTest.verbose) {
            std::printf("  [columnClimate-pressure] marsSpread=%.2f K venusSpread=%.2f K\n", marsSpreadKelvin,
                        venusSpreadKelvin);
        }
        requireSimulationCondition(
            failures,
            marsEvolved.has_value() && venusEvolved.has_value() && marsSpreadKelvin > 35.0 && venusSpreadKelvin < 5.0 &&
                marsSpreadKelvin > 8.0 * venusSpreadKelvin,
            "Mars-pressure atmosphere (600 Pa) retains strong equator-to-pole contrast (> 35 K) while Venus-pressure "
            "(90 bar) super-transports heat to near-isothermal (< 5 K)");
    }

    // 4. Asymmetric sea-ice ocean basal heat flux + terrestrial snow albedo blend + exact Hess's-law conservation.
    auto seaIceBuilt = buildCoupledHeatPlanet(2U, true, false);
    if (seaIceBuilt) {
        auto& columns = *seaIceBuilt;
        const auto& grid = *columns.grid;
        const std::uint32_t cellCount = columns.columnCount();
        constexpr double waterDensity = planetColumns::referenceWaterDensityKilogramsPerCubicMeter;
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            columns.waterMassKilograms[cellIndex] = 2000.0 * grid.cellAreasSquareMeters[cellIndex] * waterDensity;
            columns.basalHeatFluxWattsPerSquareMeter[cellIndex] = 0.06;
        }
        resetSolidThermalColumnsAtTemperature(columns, 282.0);
        // Set two cold ocean cells to identical sub-freezing 258 K: cell 0 gets warm WBC flux (45 W/m^2), cell 1 gets
        // cold subpolar divergence flux (3 W/m^2).
        columns.surfaceTemperatureKelvin[0U] = 258.0;
        columns.surfaceTemperatureKelvin[1U] = 258.0;
        configureEarthOneBarAtmosphere(columns, 282.0, 100'000.0, 40.0, 0.0);

        std::vector<double> oceanBasalHeatFlux(cellCount,
                                               columnHydrosphere::temperatePolarOceanHeatFluxWattsPerSquareMeter);
        oceanBasalHeatFlux[0U] = columnClimate::computeOceanBasalHeatFluxWattsPerSquareMeter(87.5);
        oceanBasalHeatFlux[1U] = columnClimate::computeOceanBasalHeatFluxWattsPerSquareMeter(-17.5);

        const auto beforeIce = columns;
        const auto iceResult = columnHydrosphere::evaluateColumnSeaIce(columns, 0.0, nullptr, oceanBasalHeatFlux);
        const auto iceVerified = planetColumns::verifyPlanetColumnStep(beforeIce, columns);
        const double warmBoundaryIceThickness =
            columns.surfaceIceMassKilograms[0U] /
            (grid.cellAreasSquareMeters[0U] * columnHydrosphere::seaIceDensityKilogramsPerCubicMeter);
        const double coldBoundaryIceThickness =
            columns.surfaceIceMassKilograms[1U] /
            (grid.cellAreasSquareMeters[1U] * columnHydrosphere::seaIceDensityKilogramsPerCubicMeter);
        const double snowDryAlbedo =
            columnHydrosphere::computeColumnSurfaceBondAlbedo(1.0, 0.0, 0.0, 0.0, 0.0, 260.0, 1.0);
        const double bareDryAlbedo =
            columnHydrosphere::computeColumnSurfaceBondAlbedo(1.0, 0.0, 0.0, 0.0, 0.0, 260.0, 0.0);

        if (currentTest.verbose) {
            std::printf(
                "  [columnClimate-seaice] warmFlux=%.1f W/m^2 warmH=%.2f m | coldFlux=%.1f W/m^2 coldH=%.2f m | "
                "snowAlbedo=%.2f bareAlbedo=%.2f\n",
                oceanBasalHeatFlux[0U], warmBoundaryIceThickness, oceanBasalHeatFlux[1U], coldBoundaryIceThickness,
                snowDryAlbedo, bareDryAlbedo);
        }
        requireSimulationCondition(
            failures,
            iceVerified.has_value() && iceResult.iceCoveredColumnCount >= 2U && oceanBasalHeatFlux[0U] > 40.0 &&
                oceanBasalHeatFlux[1U] < 5.0 && warmBoundaryIceThickness > 0.0 &&
                coldBoundaryIceThickness > 5.0 * warmBoundaryIceThickness &&
                std::abs(snowDryAlbedo - columnHydrosphere::terrestrialSnowSurfaceBondAlbedo) < 1.0e-12 &&
                std::abs(bareDryAlbedo - 0.08) < 1.0e-12,
            "Warm western-boundary ocean basal heat flux thins sea ice sharply vs cold subpolar flux with exact "
            "Hess's-law conservation, and terrestrial snow cover blends dry-land albedo smoothly to 0.65");
    }
}

inline void checkCoupledSubtropicalAnticycloneAndHumidityRadiativeForcing(int& failures) {
    auto built = buildCoupledHeatPlanet(3U, true, false);
    requireSimulationCondition(failures, built.has_value(), "Coupled subtropical anticyclone planet initializes");
    if (!built) {
        return;
    }
    auto columns = std::move(*built);
    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();
    constexpr double waterDensity = planetColumns::referenceWaterDensityKilogramsPerCubicMeter;

    // Earth-proportioned planet (~70% ocean in longitude [-125 deg, +125 deg], ~30% bare felsic continent outside
    // |lon| > 125 deg); uniform initial 288 K with zero manually prescribed warm-continent temperature offset. Coupled
    // EBM equilibration naturally leaves high-albedo felsic land cooler than ocean, so boundary-layer Bowen sensible
    // heating must restore clockwise NH / counter-clockwise SH oceanic subtropical anticyclones (equatorward
    // continental west coast at lon ~ +125 deg, poleward continental east coast at lon ~ -125 deg).
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double longitudeDegrees = computeEastLongitudeDegrees(grid.cellDirections[cellIndex]);
        const double area = grid.cellAreasSquareMeters[cellIndex];
        if (std::abs(longitudeDegrees) <= 125.0) {
            columns.elevationMeters[cellIndex] = -4000.0;
            columns.waterMassKilograms[cellIndex] = 4000.0 * area * waterDensity;
        } else {
            columns.elevationMeters[cellIndex] = 300.0;
            columns.waterMassKilograms[cellIndex] = 0.0;
            columns.felsicMassKilograms[cellIndex] =
                30'000.0 * planetColumns::referenceFelsicDensityKilogramsPerCubicMeter * area;
            columns.basaltMassKilograms[cellIndex] =
                5'000.0 * planetColumns::referenceBasaltDensityKilogramsPerCubicMeter * area;
        }
    }
    planetColumns::seedPlanetStratigraphyFromBulkScalars(columns);
    resetSolidThermalColumnsAtTemperature(columns, 288.0);
    configureEarthOneBarAtmosphere(columns, 288.0, 100'000.0, 64.0, 0.0);

    core::WorkQueue workQueue(4U);
    const time::PhysicalInterval equilibrationInterval{
        .beginSeconds = time::ExactSeconds{static_cast<std::int64_t>(chronology::planetGenerationEnd.epochSeconds)},
        .durationSeconds = time::ExactSeconds{static_cast<std::int64_t>(2.0e6 * chronology::secondsPerJulianYear)},
    };
    const auto equilibrated = columnThermal::evolveColumnThermal(columns, equilibrationInterval, {}, &workQueue);
    const double presentEpochSeconds = static_cast<double>(chronology::planetGenerationEnd.epochSeconds);
    const auto coupledWind = columnClimate::evaluateTwoDimensionalSurfaceWind(columns, presentEpochSeconds, &workQueue);

    double northernWestCoastNorthSum = 0.0;
    std::uint32_t northernWestCoastCount = 0U;
    double northernEastCoastNorthSum = 0.0;
    std::uint32_t northernEastCoastCount = 0U;
    double southernWestCoastNorthSum = 0.0;
    std::uint32_t southernWestCoastCount = 0U;
    double southernEastCoastNorthSum = 0.0;
    std::uint32_t southernEastCoastCount = 0U;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double latitudeDegrees = computeLatitudeDegrees(grid.cellDirections[cellIndex]);
        const double longitudeDegrees = computeEastLongitudeDegrees(grid.cellDirections[cellIndex]);
        const double windNorth = coupledWind.windNorthMetersPerSecond[cellIndex];
        if (latitudeDegrees > 15.0 && latitudeDegrees < 34.0) {
            if (longitudeDegrees > 100.0 && longitudeDegrees < 132.0) {
                northernWestCoastNorthSum += windNorth;
                ++northernWestCoastCount;
            } else if (longitudeDegrees < -100.0 && longitudeDegrees > -132.0) {
                northernEastCoastNorthSum += windNorth;
                ++northernEastCoastCount;
            }
        } else if (latitudeDegrees < -15.0 && latitudeDegrees > -34.0) {
            if (longitudeDegrees > 100.0 && longitudeDegrees < 132.0) {
                southernWestCoastNorthSum += windNorth;
                ++southernWestCoastCount;
            } else if (longitudeDegrees < -100.0 && longitudeDegrees > -132.0) {
                southernEastCoastNorthSum += windNorth;
                ++southernEastCoastCount;
            }
        }
    }
    const double northernWestCoastMeanNorth =
        northernWestCoastCount > 0U ? (northernWestCoastNorthSum / static_cast<double>(northernWestCoastCount)) : 0.0;
    const double northernEastCoastMeanNorth =
        northernEastCoastCount > 0U ? (northernEastCoastNorthSum / static_cast<double>(northernEastCoastCount)) : 0.0;
    const double southernWestCoastMeanNorth =
        southernWestCoastCount > 0U ? (southernWestCoastNorthSum / static_cast<double>(southernWestCoastCount)) : 0.0;
    const double southernEastCoastMeanNorth =
        southernEastCoastCount > 0U ? (southernEastCoastNorthSum / static_cast<double>(southernEastCoastCount)) : 0.0;

    // Verify 2D committed precipitable-water modulation of terrestrial snow cover and zero-sum local humidity
    // cloud-albedo + water-vapor greenhouse radiative forcing with exact conservation (< 1e-14) and 1T == 4T parity.
    auto moistureCoupledColumns = columns;
    moistureCoupledColumns.moisturePrecipitableWaterWarmStartKilogramsPerSquareMeter.assign(cellCount, 20.0F);
    std::vector<std::uint32_t> aridColdLandCells;
    std::vector<std::uint32_t> humidColdLandCells;
    std::vector<std::uint32_t> drySubtropicalLandCells;
    std::vector<std::uint32_t> humidSubtropicalLandCells;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double absoluteLatitude = std::abs(computeLatitudeDegrees(grid.cellDirections[cellIndex]));
        const double longitudeDegrees = computeEastLongitudeDegrees(grid.cellDirections[cellIndex]);
        if (moistureCoupledColumns.waterMassKilograms[cellIndex] == 0.0) {
            if (longitudeDegrees > 125.0) {
                moistureCoupledColumns.moisturePrecipitableWaterWarmStartKilogramsPerSquareMeter[cellIndex] = 3.0F;
                if (absoluteLatitude > 52.0 && absoluteLatitude < 74.0) {
                    moistureCoupledColumns.surfaceTemperatureKelvin[cellIndex] = 268.0;
                    aridColdLandCells.push_back(cellIndex);
                } else if (absoluteLatitude > 15.0 && absoluteLatitude < 32.0) {
                    drySubtropicalLandCells.push_back(cellIndex);
                }
            } else if (longitudeDegrees < -125.0) {
                moistureCoupledColumns.moisturePrecipitableWaterWarmStartKilogramsPerSquareMeter[cellIndex] = 45.0F;
                if (absoluteLatitude > 52.0 && absoluteLatitude < 74.0) {
                    moistureCoupledColumns.surfaceTemperatureKelvin[cellIndex] = 268.0;
                    humidColdLandCells.push_back(cellIndex);
                } else if (absoluteLatitude > 15.0 && absoluteLatitude < 32.0) {
                    humidSubtropicalLandCells.push_back(cellIndex);
                }
            }
        }
    }
    const auto oceanField =
        columnClimate::evaluatePlanetaryOceanCirculation(moistureCoupledColumns, coupledWind, &workQueue);
    std::vector<double> latitudeFactors(cellCount, 1.0);
    double solidAngleSum = 0.0;
    double factorSum = 0.0;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double factor =
            columnThermal::annualMeanLatitudeInsolationFactor(grid.cellDirections[cellIndex].coordinateY);
        latitudeFactors[cellIndex] = factor;
        solidAngleSum += grid.cellSolidAnglesSteradians[cellIndex];
        factorSum += grid.cellSolidAnglesSteradians[cellIndex] * factor;
    }
    for (double& factor : latitudeFactors) {
        factor *= solidAngleSum / factorSum;
    }
    const auto radiativeProperties = columnAtmosphere::evaluateAtmosphericRadiativeProperties(
        moistureCoupledColumns.atmosphere, moistureCoupledColumns.parameters.surfaceGravityMetersPerSecondSquared,
        288.0, 0.12, 1.0e21);
    const columnClimate::LateralClimateHeatTransportInputs heatInputs{
        .solarConstantWattsPerSquareMeter = moistureCoupledColumns.parameters.presentSolarConstantWattsPerSquareMeter,
        .baseGreenhouseBlanketingFactor = radiativeProperties.greenhouseBlanketingFactor,
        .atmosphericInfraredOpticalDepth = radiativeProperties.infraredOpticalDepth,
        .atmosphericShortwaveAlbedo = radiativeProperties.atmosphericShortwaveAlbedo,
        .meanBareBondAlbedo = 0.12,
        .globalEffectiveBondAlbedo = radiativeProperties.effectiveBondAlbedo,
        .meanSurfaceTemperatureKelvin = 288.0,
        .totalSpatialSurfaceWaterMassKilograms = 1.0e21,
        .latitudeInsolationFactors = latitudeFactors,
        .atmosphereActive = true,
    };
    const auto humidityForcingSingle = columnClimate::evaluateLateralClimateHeatTransport(
        moistureCoupledColumns, coupledWind, oceanField, heatInputs, nullptr);
    const auto humidityForcingMulti = columnClimate::evaluateLateralClimateHeatTransport(
        moistureCoupledColumns, coupledWind, oceanField, heatInputs, &workQueue);

    double totalAbsolutePower = 0.0;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        totalAbsolutePower += grid.cellAreasSquareMeters[cellIndex] *
                              std::abs(humidityForcingSingle.lateralHeatFluxWattsPerSquareMeter[cellIndex]);
    }
    const double humidityRelativeFluxResidual =
        totalAbsolutePower > 0.0 ? (std::abs(humidityForcingSingle.edgeHeatFluxCheckResidualWatts) / totalAbsolutePower)
                                 : 1.0;
    double aridSnowSum = 0.0;
    for (std::uint32_t cellIndex : aridColdLandCells) {
        aridSnowSum += humidityForcingSingle.terrestrialSnowCoverFraction[cellIndex];
    }
    double humidSnowSum = 0.0;
    for (std::uint32_t cellIndex : humidColdLandCells) {
        humidSnowSum += humidityForcingSingle.terrestrialSnowCoverFraction[cellIndex];
    }
    const double aridMeanSnow =
        !aridColdLandCells.empty() ? (aridSnowSum / static_cast<double>(aridColdLandCells.size())) : 0.0;
    const double humidMeanSnow =
        !humidColdLandCells.empty() ? (humidSnowSum / static_cast<double>(humidColdLandCells.size())) : 0.0;
    double dryGreenhouseSum = 0.0;
    for (std::uint32_t cellIndex : drySubtropicalLandCells) {
        dryGreenhouseSum += humidityForcingSingle.localGreenhouseFactor[cellIndex];
    }
    double humidGreenhouseSum = 0.0;
    for (std::uint32_t cellIndex : humidSubtropicalLandCells) {
        humidGreenhouseSum += humidityForcingSingle.localGreenhouseFactor[cellIndex];
    }
    const double dryMeanGreenhouse = !drySubtropicalLandCells.empty()
                                         ? (dryGreenhouseSum / static_cast<double>(drySubtropicalLandCells.size()))
                                         : 0.0;
    const double humidMeanGreenhouse =
        !humidSubtropicalLandCells.empty()
            ? (humidGreenhouseSum / static_cast<double>(humidSubtropicalLandCells.size()))
            : 0.0;
    const bool humidityParity =
        humidityForcingSingle.lateralHeatFluxWattsPerSquareMeter ==
            humidityForcingMulti.lateralHeatFluxWattsPerSquareMeter &&
        humidityForcingSingle.localGreenhouseFactor == humidityForcingMulti.localGreenhouseFactor &&
        humidityForcingSingle.terrestrialSnowCoverFraction == humidityForcingMulti.terrestrialSnowCoverFraction;

    if (currentTest.verbose) {
        std::printf("  [columnClimate-coupled-gyre] NH(west=%.2f east=%.2f) SH(west=%.2f east=%.2f) | "
                    "snow(arid=%.3f humid=%.3f) G(dry=%.4f humid=%.4f) fluxRes=%.3e\n",
                    northernWestCoastMeanNorth, northernEastCoastMeanNorth, southernWestCoastMeanNorth,
                    southernEastCoastMeanNorth, aridMeanSnow, humidMeanSnow, dryMeanGreenhouse, humidMeanGreenhouse,
                    humidityRelativeFluxResidual);
    }

    requireSimulationCondition(
        failures,
        equilibrated.has_value() && northernWestCoastCount >= 4U && northernEastCoastCount >= 4U &&
            southernWestCoastCount >= 4U && southernEastCoastCount >= 4U &&
            northernEastCoastMeanNorth > northernWestCoastMeanNorth + 0.25 &&
            southernWestCoastMeanNorth > southernEastCoastMeanNorth + 0.25 && northernWestCoastMeanNorth < 0.0 &&
            southernWestCoastMeanNorth > 0.0 && humidityParity && humidityRelativeFluxResidual < 1.0e-14 &&
            !aridColdLandCells.empty() && !humidColdLandCells.empty() && humidMeanSnow > aridMeanSnow + 0.10 &&
            !drySubtropicalLandCells.empty() && !humidSubtropicalLandCells.empty() &&
            dryMeanGreenhouse < humidMeanGreenhouse,
        "Coupled EBM-wind run without prescribed warm continent restores clockwise NH / counter-clockwise SH oceanic "
        "subtropical anticyclones, 2D precipitable water modulates terrestrial snow cover, and zero-sum local humidity "
        "radiative forcing conserves global energy (< 1e-14) with 1T == 4T parity");
}

inline void checkThinCrustGeothermalConductanceRegularization(int& failures) {
    constexpr double cellAreaSquareMeters = 5.0e10;
    constexpr double halfMillionYearSeconds = 0.5e6 * chronology::secondsPerJulianYear;
    constexpr double lithosphereMeters = 30'000.0;

    // 1. Excavated 176 m shock crater at 4,500 K over 30 km lithosphere: exact 2-node Backward-Euler coupling caps
    //    effective conductance by C_c/(A*dt) + G_mc rather than the bare 0.50 W/(m^2*K) upper-crust ceiling.
    planetColumns::ColumnCrustBulkProperties shockedCraterBulk{};
    shockedCraterBulk.totalThicknessMeters = 176.0;
    shockedCraterBulk.totalMassKilograms =
        176.0 * planetColumns::referenceBasaltDensityKilogramsPerCubicMeter * cellAreaSquareMeters;
    const auto craterCoupling = columnClimate::detail::evaluateEffectiveClimateGeothermalCoupling(
        shockedCraterBulk, cellAreaSquareMeters, lithosphereMeters, 2.5, 4500.0, 1850.0, halfMillionYearSeconds);
    const double craterGeothermalFlux =
        craterCoupling.conductanceWattsPerSquareMeterKelvin * (craterCoupling.interiorTemperatureKelvin - 300.0);

    // 2. Iron-rich subducted trench stripped to 0.2 m crust (k_c = 20 W/(m*K)) over 30 km lithosphere.
    planetColumns::ColumnCrustBulkProperties ironTrenchBulk{};
    ironTrenchBulk.totalThicknessMeters = 0.2;
    ironTrenchBulk.ironMassFraction = 0.5;
    ironTrenchBulk.totalMassKilograms = 0.2 * 5'000.0 * cellAreaSquareMeters;
    const auto trenchCoupling = columnClimate::detail::evaluateEffectiveClimateGeothermalCoupling(
        ironTrenchBulk, cellAreaSquareMeters, lithosphereMeters, 20.0, 500.0, 1600.0, halfMillionYearSeconds);
    const auto steadyStateCoupling = columnClimate::detail::evaluateEffectiveClimateGeothermalCoupling(
        ironTrenchBulk, cellAreaSquareMeters, lithosphereMeters, 20.0, 500.0, 1600.0, 0.0);
    const double expectedSteadyConductance =
        1.0 / (1.0 / 20.0 + (lithosphereMeters - 1.0) / planetColumns::mantleThermalConductivityWattsPerMeterKelvin);

    // 3. Live 0.5 Myr thermal evolution on a planet with a single 176 m, 4,500 K shocked crater cell stays warm and
    //    physically bounded (no T_surf -> 2.7 K or mantle-freeze pinhole) with exact step conservation.
    auto craterPlanet = buildCoupledHeatPlanet(2U, true, false);
    bool liveCraterThermalBounded = false;
    if (craterPlanet) {
        auto& columns = *craterPlanet;
        const double area0 = columns.grid->cellAreasSquareMeters[0U];
        columns.basaltThicknessMeters[0U] = 176.0;
        columns.basaltMassKilograms[0U] = 176.0 * planetColumns::referenceBasaltDensityKilogramsPerCubicMeter * area0;
        columns.felsicThicknessMeters[0U] = 0.0;
        columns.felsicMassKilograms[0U] = 0.0;
        planetColumns::seedColumnStratigraphyFromBulkScalars(columns, 0U);
        columns.lithosphereThicknessMeters[0U] = lithosphereMeters;
        columns.crustTemperatureKelvin[0U] = 4500.0;
        columns.surfaceTemperatureKelvin[0U] = 1200.0;
        columns.mantleTemperatureKelvin[0U] = 1850.0;
        columns.crustInternalEnergyJoules[0U] =
            columns.basaltMassKilograms[0U] * planetColumns::crustSpecificEnthalpyJoulesPerKilogram(4500.0, 0.0, 0.0);
        columns.mantleInternalEnergyJoules[0U] =
            columns.mantleMassKilograms[0U] * planetColumns::mantleSpecificEnthalpyJoulesPerKilogram(1850.0);
        columns.surfaceLiquidFraction[0U] = 1.0;
        configureEarthOneBarAtmosphere(columns, 288.0, 100'000.0, 400.0, 0.0);
        const auto beforeCrater = columns;
        const time::PhysicalInterval halfMillionYearInterval{
            .beginSeconds = time::ExactSeconds{static_cast<std::int64_t>(chronology::planetGenerationEnd.epochSeconds)},
            .durationSeconds = time::ExactSeconds{static_cast<std::int64_t>(halfMillionYearSeconds)},
        };
        const auto evolved = columnThermal::evolveColumnThermal(columns, halfMillionYearInterval, {}, nullptr);
        const auto verified = planetColumns::verifyPlanetColumnStep(beforeCrater, columns);
        liveCraterThermalBounded = evolved.has_value() && verified.has_value() &&
                                   columns.surfaceTemperatureKelvin[0U] > 200.0 &&
                                   columns.mantleTemperatureKelvin[0U] > 1400.0;
    }

    requireSimulationCondition(
        failures,
        craterCoupling.conductanceWattsPerSquareMeterKelvin < 2.0e-4 && craterGeothermalFlux < 1.0 &&
            trenchCoupling.conductanceWattsPerSquareMeterKelvin < 2.0e-4 &&
            std::abs(steadyStateCoupling.conductanceWattsPerSquareMeterKelvin - expectedSteadyConductance) <
                1.0e-12 * expectedSteadyConductance &&
            std::abs(steadyStateCoupling.interiorTemperatureKelvin - 1600.0) < 1.0e-12 && liveCraterThermalBounded,
        "Exact 2-node Backward-Euler climate geothermal coupling eliminates thin-crust crater/trench conductance "
        "singularities (< 2e-4 W/(m^2*K)), matches steady Fourier conduction at dt == 0, and preserves conservation");
}

inline void verifyColumnClimateHeat(int& failures) {
    checkHeterogeneousEarthConservationContrastLapseAndParity(failures);
    checkCoupledSubtropicalAnticycloneAndHumidityRadiativeForcing(failures);
    checkVacuumUniformPressureRegimesAndAsymmetricSeaIce(failures);
    checkThinCrustGeothermalConductanceRegularization(failures);
}

} // namespace derivean::simulation::test::columnClimateHeatDetail
