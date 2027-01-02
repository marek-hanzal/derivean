// Cohesive planetary column array-shape, scalar parameter, and conservation-ledger validator (252 lines).
#include "planet-columns/fn/PlanetColumnBalance.hpp"

#include "column-stratigraphy/constant/ColumnStratigraphyConstants.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "planet-columns/fn/PlanetColumnBalanceInternal.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <format>
#include <vector>

namespace derivean::simulation::planetColumns {
namespace {

[[nodiscard]] bool isFiniteVector3(const core::Vector3Double& vector) noexcept {
    return std::isfinite(vector.coordinateX) && std::isfinite(vector.coordinateY) && std::isfinite(vector.coordinateZ);
}

[[nodiscard]] bool isValidNonNegativeCompensatedScalar(double value, double compensation, double total) noexcept {
    return std::isfinite(value) && value >= 0.0 && std::isfinite(compensation) && std::isfinite(total) && total >= 0.0;
}

} // namespace

namespace detail {

std::expected<void, std::string> validatePlanetColumnsScalarsAndLedgers(const PlanetColumns& columns,
                                                                        core::WorkQueue* workQueue) {
    if (!columns.grid || columns.grid->totalCellCount == 0U) {
        return std::unexpected("PlanetColumns requires a non-empty neutral VoronoiSphereGrid");
    }
    const std::size_t cellCount = columns.grid->totalCellCount;
    const auto hasColumnCount = [&](const auto& array) noexcept {
        return array.size() == cellCount;
    };
    if (!hasColumnCount(columns.mantleMassKilograms) || !hasColumnCount(columns.mantleTemperatureKelvin) ||
        !hasColumnCount(columns.mantleInternalEnergyJoules) || !hasColumnCount(columns.surfaceTemperatureKelvin) ||
        !hasColumnCount(columns.surfaceHeatFluxWattsPerSquareMeter) ||
        !hasColumnCount(columns.basalHeatFluxWattsPerSquareMeter) ||
        !hasColumnCount(columns.lithosphereThicknessMeters) || !hasColumnCount(columns.surfaceLiquidFraction) ||
        !hasColumnCount(columns.basaltMassKilograms) || !hasColumnCount(columns.felsicMassKilograms) ||
        !hasColumnCount(columns.surfaceIronMassKilograms) || !hasColumnCount(columns.crustalPoreFluidMassKilograms) ||
        !hasColumnCount(columns.cratonicKeelThicknessMeters) || !hasColumnCount(columns.crustTemperatureKelvin) ||
        !hasColumnCount(columns.crustInternalEnergyJoules) || !hasColumnCount(columns.crustAgeSeconds) ||
        !hasColumnCount(columns.relaxedCrustalMassPerAreaKilogramsPerSquareMeter) ||
        !hasColumnCount(columns.waterMassKilograms) || !hasColumnCount(columns.surfaceIceMassKilograms) ||
        !hasColumnCount(columns.surfaceIceFraction) || !hasColumnCount(columns.coarseSiliciclasticMassKilograms) ||
        !hasColumnCount(columns.fineSiliciclasticMassKilograms) ||
        !hasColumnCount(columns.crustCarbonateCarbonDioxideMassKilograms) ||
        !hasColumnCount(columns.evaporiteThicknessMeters) || !hasColumnCount(columns.sedimentLithificationFraction) ||
        !hasColumnCount(columns.maficVolcanicEdificeThicknessMeters) ||
        !hasColumnCount(columns.felsicVolcanicEdificeThicknessMeters) ||
        !hasColumnCount(columns.glacialErosionDepthMeters) || !hasColumnCount(columns.soilRegolithMassKilograms) ||
        !hasColumnCount(columns.vegetationCarbonMassKilograms) ||
        !hasColumnCount(columns.biogenicCarbonateCarbonDioxideMassKilograms) ||
        !hasColumnCount(columns.basaltThicknessMeters) || !hasColumnCount(columns.felsicThicknessMeters) ||
        !hasColumnCount(columns.crustalTotalThicknessMeters) ||
        !hasColumnCount(columns.crustalTotalMassPerAreaKilogramsPerSquareMeter) ||
        !hasColumnCount(columns.crustalAiryElevationMeters) ||
        !hasColumnCount(columns.crustalHydrostaticMomentKilogramsPerMeter) ||
        !hasColumnCount(columns.crustalThermalResistanceSquareMeterKelvinPerWatt) ||
        !hasColumnCount(columns.crustalUpperHalfThermalResistanceSquareMeterKelvinPerWatt) ||
        !hasColumnCount(columns.flexuralDeflectionMeters) || !hasColumnCount(columns.elevationMeters) ||
        !hasColumnCount(columns.mantleBuoyancyPotentialKelvin) ||
        !hasColumnCount(columns.climatePotentialTemperatureWarmStartKelvin) ||
        !hasColumnCount(columns.oceanStreamfunctionWarmStartCubicMetersPerSecond) ||
        !hasColumnCount(columns.moisturePrecipitableWaterWarmStartKilogramsPerSquareMeter) ||
        !hasColumnCount(columns.mantleVelocityEastMetersPerSecond) ||
        !hasColumnCount(columns.mantleVelocityNorthMetersPerSecond) ||
        !hasColumnCount(columns.plateVelocityEastMetersPerSecond) ||
        !hasColumnCount(columns.plateVelocityNorthMetersPerSecond) || !hasColumnCount(columns.strainRatePerSecond) ||
        !hasColumnCount(columns.brittleDamage) || !hasColumnCount(columns.lithosphereFabric) ||
        !hasColumnCount(columns.slabPullLoadKilogramsPerSquareMeter) ||
        !hasColumnCount(columns.slabPullForceNewtonsPerMeter) || !hasColumnCount(columns.slabPullDirectionEast) ||
        !hasColumnCount(columns.slabPullDirectionNorth)) {
        return std::unexpected("PlanetColumns SoA array sizes do not match carrier grid");
    }
    const auto& stratigraphy = columns.stratigraphy;
    if (stratigraphy.columnCount != cellCount || !hasColumnCount(stratigraphy.activeUnitCount) ||
        !hasColumnCount(stratigraphy.erosionHiatusPending) || stratigraphy.layers.empty() ||
        stratigraphy.layers.size() > columnStratigraphy::maximumStratigraphicUnitsPerColumn ||
        !hasColumnCount(stratigraphy.exposedSurface.exposedThicknessMeters) ||
        !hasColumnCount(stratigraphy.exposedSurface.exposedCrystallineMaficFraction) ||
        !hasColumnCount(stratigraphy.exposedSurface.exposedCrystallineFelsicFraction) ||
        !hasColumnCount(stratigraphy.exposedSurface.exposedCoarseClasticFraction) ||
        !hasColumnCount(stratigraphy.exposedSurface.exposedFineClasticFraction) ||
        !hasColumnCount(stratigraphy.exposedSurface.exposedCarbonateFraction) ||
        !hasColumnCount(stratigraphy.exposedSurface.exposedEvaporiteFraction) ||
        !hasColumnCount(stratigraphy.exposedSurface.exposedCementationFraction)) {
        return std::unexpected("PlanetColumns stratigraphy state array sizes do not match carrier grid");
    }
    for (const auto& layer : stratigraphy.layers) {
        if (!hasColumnCount(layer.maficSilicateMassPerAreaKilogramsPerSquareMeter) ||
            !hasColumnCount(layer.felsicSilicateMassPerAreaKilogramsPerSquareMeter) ||
            !hasColumnCount(layer.coarseClasticMassPerAreaKilogramsPerSquareMeter) ||
            !hasColumnCount(layer.fineClasticMassPerAreaKilogramsPerSquareMeter) ||
            !hasColumnCount(layer.carbonateCarbonDioxideMassPerAreaKilogramsPerSquareMeter) ||
            !hasColumnCount(layer.evaporiteMassPerAreaKilogramsPerSquareMeter) ||
            !hasColumnCount(layer.surfaceIronMassPerAreaKilogramsPerSquareMeter) ||
            !hasColumnCount(layer.poreFluidMassPerAreaKilogramsPerSquareMeter) ||
            !hasColumnCount(layer.dissolvedCarbonateSoluteMassPerAreaKilogramsPerSquareMeter) ||
            !hasColumnCount(layer.dissolvedSilicaAndIronSoluteMassPerAreaKilogramsPerSquareMeter) ||
            !hasColumnCount(layer.dissolvedHaliteSaltsSoluteMassPerAreaKilogramsPerSquareMeter) ||
            !hasColumnCount(layer.porosityFraction) || !hasColumnCount(layer.cementationFraction) ||
            !hasColumnCount(layer.brittleDamageFraction) || !hasColumnCount(layer.fabricCoherenceFraction) ||
            !hasColumnCount(layer.fabricStrikeRadians) || !hasColumnCount(layer.depositionLocalizationFraction) ||
            !hasColumnCount(layer.transportSourceAzimuthRadians) || !hasColumnCount(layer.basalUnconformitySharpness) ||
            !hasColumnCount(layer.depositionTimeGigayears) || !hasColumnCount(layer.causalHistoryEventIdentifier)) {
            return std::unexpected("PlanetColumns stratigraphy horizon layer sizes do not match carrier grid");
        }
    }
    if (!std::isfinite(columns.parameters.referenceRadiusMeters) || !(columns.parameters.referenceRadiusMeters > 0.0) ||
        !std::isfinite(columns.parameters.surfaceGravityMetersPerSecondSquared) ||
        !(columns.parameters.surfaceGravityMetersPerSecondSquared > 0.0) ||
        !std::isfinite(columns.parameters.totalMassKilograms) || !(columns.parameters.totalMassKilograms > 0.0) ||
        !std::isfinite(columns.parameters.presentSolarConstantWattsPerSquareMeter) ||
        columns.parameters.presentSolarConstantWattsPerSquareMeter < 0.0) {
        return std::unexpected("PlanetColumns scalar planet parameters are invalid");
    }
    const auto& bolideLedger = columns.bolideLedger;
    if (!std::isfinite(columns.core.radiusMeters) || !(columns.core.radiusMeters > 0.0) ||
        !(columns.core.radiusMeters < columns.parameters.referenceRadiusMeters) ||
        !std::isfinite(columns.core.massKilograms) || !(columns.core.massKilograms > 0.0) ||
        !std::isfinite(columns.core.specificHeatCapacityJoulesPerKilogramKelvin) ||
        !(columns.core.specificHeatCapacityJoulesPerKilogramKelvin > 0.0) ||
        !std::isfinite(columns.core.temperatureKelvin) || !(columns.core.temperatureKelvin > 0.0) ||
        !std::isfinite(columns.core.internalEnergyJoules) || !(columns.core.internalEnergyJoules >= 0.0) ||
        !std::isfinite(columns.core.internalEnergyCompensationJoules) || !std::isfinite(columns.elapsedSeconds) ||
        columns.elapsedSeconds < 0.0 || !std::isfinite(columns.mantleMechanicalDissipationRemainderJoules) ||
        !std::isfinite(columns.cumulativeRadiatedEnergyJoules) ||
        !std::isfinite(columns.cumulativeRadiatedEnergyCompensationJoules) ||
        !std::isfinite(columns.cumulativeSolarInputEnergyJoules) ||
        !std::isfinite(columns.cumulativeSolarInputEnergyCompensationJoules) ||
        !std::isfinite(columns.cumulativeRadiogenicHeatJoules) ||
        !std::isfinite(columns.cumulativeRadiogenicHeatCompensationJoules) ||
        !std::isfinite(columns.cumulativeMechanicalToInternalWorkJoules) ||
        !std::isfinite(columns.cumulativeMechanicalToInternalWorkCompensationJoules) ||
        !isValidNonNegativeCompensatedScalar(columns.cumulativeViscousMechanicalDissipationJoules,
                                             columns.cumulativeViscousMechanicalDissipationCompensationJoules,
                                             columns.cumulativeViscousMechanicalDissipationJoules +
                                                 columns.cumulativeViscousMechanicalDissipationCompensationJoules) ||
        !isValidNonNegativeCompensatedScalar(columns.cumulativeBuoyancyMechanicalWorkJoules,
                                             columns.cumulativeBuoyancyMechanicalWorkCompensationJoules,
                                             columns.cumulativeBuoyancyMechanicalWorkJoules +
                                                 columns.cumulativeBuoyancyMechanicalWorkCompensationJoules) ||
        !isValidNonNegativeCompensatedScalar(columns.cumulativeSegregatedCoreIronMassKilograms,
                                             columns.cumulativeSegregatedCoreIronMassCompensationKilograms,
                                             columns.cumulativeSegregatedCoreIronMassKilograms +
                                                 columns.cumulativeSegregatedCoreIronMassCompensationKilograms) ||
        !isValidNonNegativeCompensatedScalar(bolideLedger.incomingMassKilograms,
                                             bolideLedger.incomingMassCompensationKilograms,
                                             bolideLedger.totalIncomingMassKilograms()) ||
        !isValidNonNegativeCompensatedScalar(bolideLedger.coreAccretedMassKilograms,
                                             bolideLedger.coreAccretedMassCompensationKilograms,
                                             bolideLedger.totalCoreAccretedMassKilograms()) ||
        !isValidNonNegativeCompensatedScalar(bolideLedger.ironAccretedMassKilograms,
                                             bolideLedger.ironAccretedMassCompensationKilograms,
                                             bolideLedger.totalIronAccretedMassKilograms()) ||
        !isValidNonNegativeCompensatedScalar(bolideLedger.silicateAccretedMassKilograms,
                                             bolideLedger.silicateAccretedMassCompensationKilograms,
                                             bolideLedger.totalSilicateAccretedMassKilograms()) ||
        !isValidNonNegativeCompensatedScalar(bolideLedger.volatileAccretedMassKilograms,
                                             bolideLedger.volatileAccretedMassCompensationKilograms,
                                             bolideLedger.totalVolatileAccretedMassKilograms()) ||
        !isValidNonNegativeCompensatedScalar(bolideLedger.escapedMassKilograms,
                                             bolideLedger.escapedMassCompensationKilograms,
                                             bolideLedger.totalEscapedMassKilograms()) ||
        !isValidNonNegativeCompensatedScalar(bolideLedger.atmosphericEscapeMassKilograms,
                                             bolideLedger.atmosphericEscapeMassCompensationKilograms,
                                             bolideLedger.totalAtmosphericEscapeMassKilograms()) ||
        !isValidNonNegativeCompensatedScalar(bolideLedger.incomingEnthalpyJoules,
                                             bolideLedger.incomingEnthalpyCompensationJoules,
                                             bolideLedger.totalIncomingEnthalpyJoules()) ||
        !isValidNonNegativeCompensatedScalar(bolideLedger.atmosphericHeatingEnergyJoules,
                                             bolideLedger.atmosphericHeatingEnergyCompensationJoules,
                                             bolideLedger.totalAtmosphericHeatingEnergyJoules()) ||
        !isValidNonNegativeCompensatedScalar(bolideLedger.shockThermalEnergyJoules,
                                             bolideLedger.shockThermalEnergyCompensationJoules,
                                             bolideLedger.totalShockThermalEnergyJoules()) ||
        !isValidNonNegativeCompensatedScalar(bolideLedger.seismicEnergyJoules,
                                             bolideLedger.seismicEnergyCompensationJoules,
                                             bolideLedger.totalSeismicEnergyJoules()) ||
        !isValidNonNegativeCompensatedScalar(bolideLedger.ejectaWorkEnergyJoules,
                                             bolideLedger.ejectaWorkEnergyCompensationJoules,
                                             bolideLedger.totalEjectaWorkEnergyJoules()) ||
        !isValidNonNegativeCompensatedScalar(bolideLedger.escapedEnergyJoules,
                                             bolideLedger.escapedEnergyCompensationJoules,
                                             bolideLedger.totalEscapedEnergyJoules()) ||
        !isValidNonNegativeCompensatedScalar(bolideLedger.atmosphericEscapeKineticEnergyJoules,
                                             bolideLedger.atmosphericEscapeKineticEnergyCompensationJoules,
                                             bolideLedger.totalAtmosphericEscapeKineticEnergyJoules()) ||
        !isValidNonNegativeCompensatedScalar(bolideLedger.deliveredKineticEnergyJoules,
                                             bolideLedger.deliveredKineticEnergyCompensationJoules,
                                             bolideLedger.totalDeliveredKineticEnergyJoules()) ||
        !isFiniteVector3(bolideLedger.incomingLinearMomentumKilogramMetersPerSecond) ||
        !isFiniteVector3(bolideLedger.deliveredLinearMomentumKilogramMetersPerSecond) ||
        !isFiniteVector3(bolideLedger.escapedLinearMomentumKilogramMetersPerSecond) ||
        !isValidNonNegativeCompensatedScalar(bolideLedger.escapedLinearMomentumBoundKilogramMetersPerSecond,
                                             bolideLedger.escapedLinearMomentumBoundCompensationKilogramMetersPerSecond,
                                             bolideLedger.totalEscapedLinearMomentumBoundKilogramMetersPerSecond()) ||
        !isFiniteVector3(bolideLedger.incomingAngularMomentumKilogramMetersSquaredPerSecond) ||
        !isFiniteVector3(bolideLedger.deliveredAngularMomentumKilogramMetersSquaredPerSecond) ||
        !isFiniteVector3(bolideLedger.escapedAngularMomentumKilogramMetersSquaredPerSecond)) {
        return std::unexpected("PlanetColumns core reservoir or external ledger is invalid");
    }
    const double coreHeatCapacity =
        columns.core.massKilograms * columns.core.specificHeatCapacityJoulesPerKilogramKelvin;
    const double expectedCoreTemperature =
        (columns.core.internalEnergyJoules + columns.core.internalEnergyCompensationJoules) / coreHeatCapacity;
    if (!std::isfinite(expectedCoreTemperature) || std::abs(columns.core.temperatureKelvin - expectedCoreTemperature) >
                                                       1.0e-4 * std::max(expectedCoreTemperature, 1.0) + 1.0e-6) {
        return std::unexpected("PlanetColumns core reservoir temperature disagrees with internal energy");
    }
    if (auto validCatalog = validateImpactCraterCatalogState(columns.impactCraters, cellCount, workQueue);
        !validCatalog) {
        return validCatalog;
    }
    return validatePlanetAtmosphereState(columns);
}

} // namespace detail

std::expected<void, std::string> validatePlanetColumnsState(const PlanetColumns& columns, core::WorkQueue* workQueue) {
    if (auto validScalars = detail::validatePlanetColumnsScalarsAndLedgers(columns, workQueue); !validScalars) {
        return validScalars;
    }
    const std::size_t cellCount = columns.grid->totalCellCount;
    const std::size_t columnChunkSize = chooseDeterministicColumnChunkSize(cellCount);
    const std::size_t columnChunkCount = computeDeterministicChunkCount(cellCount, columnChunkSize);
    DeterministicChunkBuffer<std::size_t> chunkFirstFailedColumnBuffer(columnChunkCount, cellCount);
    std::size_t* chunkFirstFailedColumn = chunkFirstFailedColumnBuffer.data();
    dispatchDeterministicChunks(cellCount, columnChunkSize, workQueue,
                                [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
                                    for (std::size_t columnIndex = beginIndex; columnIndex < endIndex; ++columnIndex) {
                                        if (!detail::isValidColumnAtIndex(columns, columnIndex)) {
                                            chunkFirstFailedColumn[chunkIndex] = columnIndex;
                                            return;
                                        }
                                    }
                                });
    for (std::size_t chunkIndex = 0U; chunkIndex < columnChunkCount; ++chunkIndex) {
        if (chunkFirstFailedColumn[chunkIndex] < cellCount) {
            return std::unexpected(
                std::format("PlanetColumns validation failed at column {}", chunkFirstFailedColumn[chunkIndex]));
        }
    }
    return {};
}

} // namespace derivean::simulation::planetColumns
