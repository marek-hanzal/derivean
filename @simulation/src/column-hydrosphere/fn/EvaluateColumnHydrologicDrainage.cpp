// Cohesive steady-state planetary hydrologic drainage snapshot evaluator (265 lines): Budyko evaporative index,
// sub-boiling evaporation, advective moisture transport, cryosphere equilibrium, and catchment drainage routing.
#include "column-hydrosphere/fn/EvaluateColumnHydrologicDrainage.hpp"

#include "column-atmosphere/fn/VolatileSaturationLaws.hpp"
#include "column-biosphere/fn/EvaluateColumnVegetationTraits.hpp"
#include "column-climate/fn/EvaluateAdvectiveMoistureTransport.hpp"
#include "column-climate/fn/EvaluateEnvironmentalLapseRate.hpp"
#include "column-climate/fn/EvaluateTwoDimensionalSurfaceWind.hpp"
#include "column-hydrosphere/constant/ColumnHydrosphereConstants.hpp"
#include "column-hydrosphere/fn/EvaluateHydrologicBoilingMask.hpp"
#include "column-hydrosphere/fn/EvaluateHydrologicPrecipitationWeights.hpp"
#include "column-hydrosphere/fn/RouteSteadyStateCatchmentDrainage.hpp"
#include "column-hydrosphere/fn/SpatialSurfaceWaterBalance.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/ColumnLithosphereGeometry.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "scratch-memory/service/ThreadLocalVectorPool.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <vector>

namespace derivean::simulation::columnHydrosphere {
namespace {

void resizeDrainageSnapshot(ColumnHydrologicDrainageSnapshot& snapshot, std::uint32_t cellCount) {
    snapshot.grossPrecipitationMetersPerSecond.assign(cellCount, 0.0f);
    snapshot.potentialEvaporationMetersPerSecond.assign(cellCount, 0.0f);
    snapshot.netRunoffSurplusMetersPerSecond.assign(cellCount, 0.0f);
    snapshot.budykoAridityIndex.assign(cellCount, 0.0f);
    snapshot.catchmentAreaSquareMeters.assign(cellCount, 0.0f);
    snapshot.runoffDischargeCubicMetersPerSecond.assign(cellCount, 0.0f);
    snapshot.downhillFlowEast.assign(cellCount, 0.0f);
    snapshot.downhillFlowNorth.assign(cellCount, 0.0f);
    snapshot.closedBasinEvaporiteIndex.assign(cellCount, 0.0f);
    snapshot.equilibriumSnowIceFraction.assign(cellCount, 0.0f);
    snapshot.equilibriumGlacierFraction.assign(cellCount, 0.0f);
}

} // namespace

double evaluateBudykoEvaporativeIndex(double aridityIndex, double canopyCoverFraction) noexcept {
    if (std::isinf(aridityIndex) && aridityIndex > 0.0) {
        return 1.0;
    }
    if (!std::isfinite(aridityIndex) || !(aridityIndex > 0.0)) {
        return 0.0;
    }
    const double hyperbolicTangentTerm = aridityIndex < 1.0e-4 ? 1.0 : std::tanh(1.0 / aridityIndex);
    const double waterAvailabilityTerm = -std::expm1(-aridityIndex);
    const double product = aridityIndex * hyperbolicTangentTerm * waterAvailabilityTerm;
    const double baseEvaporativeIndex = std::clamp(std::sqrt(std::max(product, 0.0)), 0.0, 1.0);
    const double clampedCanopy = std::isfinite(canopyCoverFraction) ? std::clamp(canopyCoverFraction, 0.0, 1.0) : 0.0;
    if (!(clampedCanopy > 0.0)) {
        return baseEvaporativeIndex;
    }
    // Zhang et al. (2004, Water Resour. Res. 40, W02502): blend directly from abiotic Budyko (1974) to Fu (omega =
    // 2.84) forested watershed retention (E/P ~= 0.7236 at Phi = 1) with an overflow/cancellation-safe high-Phi guard.
    constexpr double forestedFuParameter = 2.84;
    double fuForest = 1.0;
    if (aridityIndex <= 1.0) {
        fuForest =
            1.0 + aridityIndex - std::pow(1.0 + std::pow(aridityIndex, forestedFuParameter), 1.0 / forestedFuParameter);
    } else if (aridityIndex <= 1.0e4) {
        const double inversePower = std::pow(aridityIndex, -forestedFuParameter);
        fuForest = 1.0 - aridityIndex * std::expm1(std::log1p(inversePower) / forestedFuParameter);
    }
    const double forestedTarget =
        std::clamp(std::max(baseEvaporativeIndex, fuForest), 0.0, std::min(1.0, aridityIndex));
    return baseEvaporativeIndex + clampedCanopy * (forestedTarget - baseEvaporativeIndex);
}

ColumnHydrologicDrainageSnapshot evaluateColumnHydrologicDrainage(
    const planetColumns::PlanetColumns& columns, const columnClimate::TwoDimensionalSurfaceWindField& surfaceWindField,
    core::WorkQueue* workQueue) {
    ColumnHydrologicDrainageSnapshot snapshot{};
    if (!columns.grid || columns.columnCount() == 0U) {
        return snapshot;
    }

    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();
    resizeDrainageSnapshot(snapshot, cellCount);

    const bool atmosphereActive =
        columns.parameters.enableAtmosphere && columns.atmosphere.surfacePressurePascals > 0.0;
    const double totalSpatialWaterMass = sumSpatialSurfaceWaterMassKilograms(columns, workQueue);
    const double condensedBufferMass =
        atmosphereActive ? std::max(0.0, columns.atmosphere.condensedSurfaceWaterMassKilograms) : 0.0;
    const double atmosphericVaporMass =
        atmosphereActive ? std::max(0.0, columns.atmosphere.atmosphericWaterVaporMassKilograms) : 0.0;
    const bool hasWaterInventory =
        (totalSpatialWaterMass > 0.0) || (condensedBufferMass > 0.0) || (atmosphericVaporMass > 0.0);

    scratchMemory::ScopedPooledVector<std::uint8_t> subBoilingMaskScratch(cellCount);
    scratchMemory::ScopedPooledVector<double> potentialEvaporationScratch(cellCount);
    scratchMemory::ScopedPooledVector<double> grossPrecipitationScratch(cellCount);
    scratchMemory::ScopedPooledVector<double> netRunoffSurplusScratch(cellCount);
    scratchMemory::ScopedPooledVector<double> aridityIndexScratch(cellCount);
    auto& subBoilingMask = subBoilingMaskScratch.get();
    auto& potentialEvaporation = potentialEvaporationScratch.get();
    auto& grossPrecipitation = grossPrecipitationScratch.get();
    auto& netRunoffSurplus = netRunoffSurplusScratch.get();
    auto& aridityIndex = aridityIndexScratch.get();
    subBoilingMask.assign(cellCount, 0U);
    potentialEvaporation.assign(cellCount, 0.0);
    grossPrecipitation.assign(cellCount, 0.0);
    netRunoffSurplus.assign(cellCount, 0.0);
    aridityIndex.assign(cellCount, 0.0);

    bool hasActiveHydrology = false;
    if (atmosphereActive) {
        const bool hasMatchingSurfaceWindField = surfaceWindField.windEastMetersPerSecond.size() == cellCount &&
                                                 surfaceWindField.windNorthMetersPerSecond.size() == cellCount &&
                                                 surfaceWindField.windSpeedTenMetersPerSecond.size() == cellCount;
        const columnClimate::TwoDimensionalSurfaceWindField emptySurfaceWindField{};
        const columnClimate::TwoDimensionalSurfaceWindField& activeSurfaceWindField =
            hasMatchingSurfaceWindField ? surfaceWindField : emptySurfaceWindField;

        const double meanSurfaceTemperature = planetColumns::computeSolidAngleWeightedMean(
            grid.cellSolidAnglesSteradians, columns.surfaceTemperatureKelvin, referenceEvaporationTemperatureKelvin,
            workQueue);
        const double boilingThresholdKelvin =
            detail::computeEffectiveLocalBoilingThresholdKelvin(columns, meanSurfaceTemperature);

        const double referenceSaturationPressure =
            columnAtmosphere::computeWaterSaturationVaporPressurePascals(referenceEvaporationTemperatureKelvin);
        const double baseAerodynamicWindFactor =
            detail::computeEvaporationAerodynamicWindFactor(columns.atmosphere.surfacePressurePascals);

        scratchMemory::ScopedPooledVector<double> wetEvaporationFluxScratch(cellCount);
        auto& wetEvaporationFlux = wetEvaporationFluxScratch.get();
        wetEvaporationFlux.assign(cellCount, 0.0);
        world::CompensatedSum subBoilingAreaSum{};
        world::CompensatedSum wetEvaporationVolumeRateSum{};
        world::CompensatedSum potentialEvaporationWeightedSum{};
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            const bool moltenOrSupercritical = detail::isColumnMoltenOrSupercritical(columns, cellIndex);
            const bool locallySuperheated =
                boilingThresholdKelvin > 0.0 && columns.surfaceTemperatureKelvin[cellIndex] > boilingThresholdKelvin;
            if (moltenOrSupercritical || locallySuperheated) {
                continue;
            }
            subBoilingMask[cellIndex] = 1U;
            const double area = std::max(grid.cellAreasSquareMeters[cellIndex], 0.0);
            const double seaIceCover = cellIndex < columns.surfaceIceFraction.size()
                                           ? std::clamp(columns.surfaceIceFraction[cellIndex], 0.0, 1.0)
                                           : 0.0;
            const double localAerodynamicWindFactor = detail::resolveColumnEvaporationAerodynamicFactor(
                baseAerodynamicWindFactor, activeSurfaceWindField, cellIndex,
                columns.waterMassKilograms[cellIndex] > 0.0, columns.parameters.uniformInsolationControl);
            const double potentialRate = detail::evaluatePotentialEvaporationMetersPerSecond(
                columns.surfaceTemperatureKelvin[cellIndex], seaIceCover, localAerodynamicWindFactor,
                referenceSaturationPressure);
            potentialEvaporation[cellIndex] = potentialRate;
            world::accumulate(subBoilingAreaSum, area);
            world::accumulate(potentialEvaporationWeightedSum, area * potentialRate);
            if (columns.waterMassKilograms[cellIndex] > 0.0) {
                wetEvaporationFlux[cellIndex] = potentialRate;
                world::accumulate(wetEvaporationVolumeRateSum, area * potentialRate);
            }
        }

        const double totalSubBoilingArea = world::combined(subBoilingAreaSum);
        const double totalWetEvaporationVolumeRate = world::combined(wetEvaporationVolumeRateSum);
        const double meanPotentialRate =
            totalSubBoilingArea > 0.0 ? (world::combined(potentialEvaporationWeightedSum) / totalSubBoilingArea) : 0.0;

        if (hasWaterInventory && totalSubBoilingArea > 0.0) {
            constexpr double waterDensity = planetColumns::referenceWaterDensityKilogramsPerCubicMeter;
            double globalVaporSupplyFlux = 0.0;
            if (!(totalWetEvaporationVolumeRate > 0.0)) {
                const double atmosphericWaterDepthMeters =
                    (atmosphericVaporMass + condensedBufferMass) / (totalSubBoilingArea * waterDensity);
                globalVaporSupplyFlux =
                    std::min(atmosphericWaterDepthMeters / atmosphericMoistureResidenceTimeSeconds, meanPotentialRate);
            }
            const double totalSteadyVolumeRate =
                totalWetEvaporationVolumeRate + totalSubBoilingArea * globalVaporSupplyFlux;
            if (totalSteadyVolumeRate > 0.0) {
                hasActiveHydrology = true;
                scratchMemory::ScopedPooledVector<double> evaporativeMassFluxScratch(cellCount);
                auto& evaporativeMassFlux = evaporativeMassFluxScratch.get();
                evaporativeMassFlux.assign(cellCount, 0.0);
                for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
                    if (subBoilingMask[cellIndex] != 0U) {
                        evaporativeMassFlux[cellIndex] =
                            (wetEvaporationFlux[cellIndex] + globalVaporSupplyFlux) * waterDensity;
                    }
                }
                const auto moistureTransport = columnClimate::evaluateAdvectiveMoistureTransport(
                    columns, activeSurfaceWindField, columns.elevationMeters, subBoilingMask, evaporativeMassFlux,
                    workQueue);
                for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
                    if (subBoilingMask[cellIndex] == 0U) {
                        continue;
                    }
                    grossPrecipitation[cellIndex] =
                        moistureTransport.grossPrecipitationRateKilogramsPerSquareMeterPerSecond[cellIndex] /
                        waterDensity;
                }
            }
        }

        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            if (subBoilingMask[cellIndex] == 0U) {
                continue;
            }
            const double potentialRate = potentialEvaporation[cellIndex];
            const double grossRate = grossPrecipitation[cellIndex];
            const double localAridity =
                std::clamp(potentialRate / std::max(grossRate, budykoAridityDenominatorFloorMetersPerSecond), 0.0,
                           maximumBudykoAridityIndex);
            aridityIndex[cellIndex] = localAridity;
            const double canopyCover =
                !(columns.waterMassKilograms[cellIndex] > 0.0)
                    ? columnBiosphere::evaluateColumnVegetationTraits(
                          columnBiosphere::computeColumnVegetationCarbonDensityKilogramsPerSquareMeter(columns,
                                                                                                       cellIndex))
                          .canopyCoverFraction
                    : 0.0;
            const double evaporativeRatio = evaluateBudykoEvaporativeIndex(localAridity, canopyCover);
            const double localNetRunoff =
                hasActiveHydrology ? std::max(0.0, grossRate * (1.0 - evaporativeRatio)) : 0.0;
            netRunoffSurplus[cellIndex] = localNetRunoff;

            snapshot.potentialEvaporationMetersPerSecond[cellIndex] = static_cast<float>(potentialRate);
            snapshot.grossPrecipitationMetersPerSecond[cellIndex] = static_cast<float>(grossRate);
            snapshot.netRunoffSurplusMetersPerSecond[cellIndex] = static_cast<float>(localNetRunoff);
            snapshot.budykoAridityIndex[cellIndex] = static_cast<float>(localAridity);

            const bool subaerialSolidLand =
                !(columns.waterMassKilograms[cellIndex] > 0.0) &&
                !planetColumns::hasSurfaceAccessiblePercolatingMelt(columns.surfaceTemperatureKelvin[cellIndex],
                                                                    columns.surfaceLiquidFraction[cellIndex],
                                                                    columns.lithosphereThicknessMeters[cellIndex]);
            if (hasActiveHydrology && subaerialSolidLand) {
                const auto cryosphere = columnClimate::evaluateTerrestrialCryosphereEquilibrium(
                    columns.surfaceTemperatureKelvin[cellIndex], grossRate, potentialRate);
                snapshot.equilibriumSnowIceFraction[cellIndex] = cryosphere.equilibriumSnowIceFraction;
                snapshot.equilibriumGlacierFraction[cellIndex] = cryosphere.equilibriumGlacierFraction;
            }
        }
    }

    detail::routeSteadyStateCatchmentDrainage(columns, subBoilingMask, grossPrecipitation, potentialEvaporation,
                                              netRunoffSurplus, aridityIndex, hasActiveHydrology, snapshot);
    return snapshot;
}

ColumnHydrologicDrainageSnapshot evaluateColumnHydrologicDrainage(const planetColumns::PlanetColumns& columns,
                                                                  double elapsedSeconds, core::WorkQueue* workQueue) {
    if (!columns.grid || columns.columnCount() == 0U || !columns.parameters.enableAtmosphere ||
        !(columns.atmosphere.surfacePressurePascals > 0.0)) {
        return evaluateColumnHydrologicDrainage(columns, columnClimate::TwoDimensionalSurfaceWindField{}, workQueue);
    }
    const auto surfaceWindField =
        columnClimate::evaluateTwoDimensionalSurfaceWind(columns, elapsedSeconds, workQueue, false);
    return evaluateColumnHydrologicDrainage(columns, surfaceWindField, workQueue);
}

} // namespace derivean::simulation::columnHydrosphere
