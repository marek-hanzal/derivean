#include "column-hydrosphere/fn/EvaluateHydrologicPrecipitationWeights.hpp"

#include "column-atmosphere/constant/ColumnAtmosphereConstants.hpp"
#include "column-atmosphere/fn/VolatileSaturationLaws.hpp"
#include "column-climate/fn/EvaluateAdvectiveMoistureTransport.hpp"
#include "column-climate/fn/EvaluateEnvironmentalLapseRate.hpp"
#include "column-climate/fn/StepClimateCacheHelpers.hpp"
#include "column-hydrosphere/constant/ColumnHydrosphereConstants.hpp"
#include "math/fn/Smoothstep.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace derivean::simulation::columnHydrosphere::detail {

double computeEvaporationAerodynamicWindFactor(double surfacePressurePascals) noexcept {
    const double surfacePressure = std::max(0.0, surfacePressurePascals);
    return 0.25 + 0.75 * (surfacePressure / (surfacePressure + 0.1 * columnAtmosphere::standardAtmospherePascals));
}

double resolveColumnEvaporationAerodynamicFactor(double baseAerodynamicFactor,
                                                 const columnClimate::TwoDimensionalSurfaceWindField& surfaceWindField,
                                                 std::size_t columnIndex, bool hasSurfaceWater,
                                                 bool uniformInsolationControl) noexcept {
    if (uniformInsolationControl || columnIndex >= surfaceWindField.windSpeedTenMetersPerSecond.size()) {
        return baseAerodynamicFactor;
    }
    const double referenceWindSpeed = hasSurfaceWater ? surfaceWindField.referenceOceanWindSpeedMetersPerSecond
                                                      : surfaceWindField.referenceLandWindSpeedMetersPerSecond;
    const double localWindSpeed = surfaceWindField.windSpeedTenMetersPerSecond[columnIndex];
    if (!(referenceWindSpeed > 0.0) || !std::isfinite(localWindSpeed)) {
        return baseAerodynamicFactor;
    }
    const double normalizedWindRatio = std::clamp(localWindSpeed / referenceWindSpeed, 0.2, 2.5);
    return baseAerodynamicFactor * (0.45 + 0.55 * normalizedWindRatio);
}

double evaluatePotentialEvaporationMetersPerSecond(double surfaceTemperatureKelvin, double surfaceIceFraction,
                                                   double aerodynamicWindFactor,
                                                   double referenceSaturationPressurePascals) noexcept {
    const double clampedTemperature =
        std::clamp(surfaceTemperatureKelvin, 110.0, columnAtmosphere::waterCriticalPointTemperatureKelvin - 1.0e-3);
    const double saturationPressure = columnAtmosphere::computeWaterSaturationVaporPressurePascals(clampedTemperature);
    const double rawSaturationRatio = saturationPressure / std::max(referenceSaturationPressurePascals, 1.0);
    const double boundedSaturationRatio =
        rawSaturationRatio / (1.0 + rawSaturationRatio / maximumEvaporationSaturationMultiplier);
    const double temperaturePhaseFactor =
        frozenSublimationRateRatio +
        (1.0 - frozenSublimationRateRatio) * math::evaluateSmoothStep(sublimationPhaseTransitionLowerKelvin,
                                                                      sublimationPhaseTransitionUpperKelvin,
                                                                      clampedTemperature);
    const double seaIceCoverFactor =
        1.0 - std::clamp(surfaceIceFraction, 0.0, 1.0) * (1.0 - frozenSublimationRateRatio);
    return referenceEarthEvaporationMetersPerSecond * boundedSaturationRatio *
           std::min(temperaturePhaseFactor, seaIceCoverFactor) * aerodynamicWindFactor;
}

double computeGrossPrecipitationWeights(const planetColumns::PlanetColumns& columns,
                                        const columnClimate::TwoDimensionalSurfaceWindField& surfaceWindField,
                                        std::span<const double> bedrockElevationMeters,
                                        std::span<const std::uint8_t> subBoilingMask,
                                        std::span<const double> evaporativeSourceField,
                                        bool hasSpatialEvaporativeSource, double globalCondensateFlux,
                                        std::vector<double>& grossPrecipitationWeightOut, core::WorkQueue* workQueue,
                                        double* grossToEvaporationRatioOut, std::vector<float>* moistureWarmStartOut) {
    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();
    const double inverseResidenceTime = 1.0 / atmosphericMoistureResidenceTimeSeconds;

    thread_local std::vector<double> evaporativeMassFlux;
    evaporativeMassFlux.assign(cellCount, 0.0);
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        if (subBoilingMask[cellIndex] == 0U) {
            continue;
        }
        const double spatialSource =
            hasSpatialEvaporativeSource ? std::max(0.0, evaporativeSourceField[cellIndex]) : 0.0;
        const double totalSourcePerArea = spatialSource + std::max(0.0, globalCondensateFlux);
        evaporativeMassFlux[cellIndex] = totalSourcePerArea * inverseResidenceTime;
    }

    const auto moistureTransport = columnClimate::evaluateAdvectiveMoistureTransport(
        columns, surfaceWindField, bedrockElevationMeters, subBoilingMask, evaporativeMassFlux, workQueue);
    if (moistureWarmStartOut != nullptr &&
        moistureTransport.columnPrecipitableWaterKilogramsPerSquareMeter.size() == cellCount) {
        columnClimate::commitFloatWarmStartVector(moistureTransport.columnPrecipitableWaterKilogramsPerSquareMeter,
                                                  *moistureWarmStartOut, true);
    }

    grossPrecipitationWeightOut.assign(cellCount, 0.0);
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        if (subBoilingMask[cellIndex] == 0U) {
            continue;
        }
        const double area = std::max(grid.cellAreasSquareMeters[cellIndex], 0.0);
        grossPrecipitationWeightOut[cellIndex] =
            area * moistureTransport.grossPrecipitationRateKilogramsPerSquareMeterPerSecond[cellIndex];
    }
    if (grossToEvaporationRatioOut != nullptr) {
        if (!moistureTransport.hasActiveStomatalRecycling) {
            *grossToEvaporationRatioOut = 1.0;
        } else {
            const double totalEvaporation = moistureTransport.totalEvaporationMassFluxKilogramsPerSecond;
            const double totalGross = moistureTransport.totalPrecipitationMassFluxKilogramsPerSecond;
            *grossToEvaporationRatioOut = (totalEvaporation > 0.0 && totalGross > 0.0)
                                              ? std::clamp(totalGross / totalEvaporation, 1.0, 1.8)
                                              : 1.0;
        }
    }
    return moistureTransport.totalPrecipitationMassFluxKilogramsPerSecond;
}

void distributeAtmosphericPrecipitationMass(
    planetColumns::PlanetColumns& columns, const columnClimate::TwoDimensionalSurfaceWindField& surfaceWindField,
    std::span<const double> unloadedBedrockElevationMeters, std::span<const std::uint8_t> subBoilingMask,
    std::span<const double> evaporativeFluxKilogramsPerSquareMeter,
    std::span<const double> potentialEvaporationMetersPerSecond, double meanPotentialEvaporationMetersPerSecond,
    double totalSubBoilingArea, double totalEvaporatedMassKilograms, double globalCondensateMassKilograms,
    double totalPrecipitableWaterMassKilograms, std::vector<double>& routedColumnWaterMassInOut,
    core::WorkQueue* workQueue, double steadyPrecipitationVolumeRateCubicMetersPerSecond,
    HydrosphereErosionClimateContext* erosionClimateOut, columnClimate::StepClimateTransferCache* stepClimateCache) {
    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();
    const double globalCondensateFlux = globalCondensateMassKilograms / std::max(totalSubBoilingArea, 1.0);

    thread_local std::vector<double> grossPrecipitationWeight;
    double grossToEvaporationRatio = 1.0;
    const double totalGrossWeight = computeGrossPrecipitationWeights(
        columns, surfaceWindField, unloadedBedrockElevationMeters, subBoilingMask,
        evaporativeFluxKilogramsPerSquareMeter, totalEvaporatedMassKilograms > 0.0, globalCondensateFlux,
        grossPrecipitationWeight, workQueue, &grossToEvaporationRatio,
        &columns.moisturePrecipitableWaterWarmStartKilogramsPerSquareMeter);
    if (erosionClimateOut != nullptr && steadyPrecipitationVolumeRateCubicMetersPerSecond > 0.0 &&
        totalSubBoilingArea > 0.0) {
        const double recycledSteadyGrossVolumeRate =
            (grossToEvaporationRatio == 1.0)
                ? steadyPrecipitationVolumeRateCubicMetersPerSecond
                : (steadyPrecipitationVolumeRateCubicMetersPerSecond * grossToEvaporationRatio);
        erosionClimateOut->subBoilingMask.assign(subBoilingMask.begin(), subBoilingMask.end());
        erosionClimateOut->potentialEvaporationMetersPerSecond.assign(potentialEvaporationMetersPerSecond.begin(),
                                                                      potentialEvaporationMetersPerSecond.end());
        erosionClimateOut->grossPrecipitationMetersPerSecond.assign(cellCount, 0.0);
        erosionClimateOut->equilibriumSnowIceFraction.assign(cellCount, 0.0F);
        erosionClimateOut->equilibriumGlacierFraction.assign(cellCount, 0.0F);
        erosionClimateOut->snowfallMassBalanceMetersPerSecond.assign(cellCount, 0.0);
        erosionClimateOut->surfaceWindField = surfaceWindField;
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            if (subBoilingMask[cellIndex] == 0U) {
                continue;
            }
            const double area = std::max(grid.cellAreasSquareMeters[cellIndex], 1.0);
            const double share = totalGrossWeight > 0.0 ? (grossPrecipitationWeight[cellIndex] / totalGrossWeight)
                                                        : (area / totalSubBoilingArea);
            const double grossRate = (recycledSteadyGrossVolumeRate * share) / area;
            erosionClimateOut->grossPrecipitationMetersPerSecond[cellIndex] = grossRate;
            const bool subaerialSolidLand =
                !(columns.waterMassKilograms[cellIndex] > 0.0) &&
                columns.surfaceLiquidFraction[cellIndex] <= planetColumns::crustMeltPercolationThreshold;
            if (subaerialSolidLand) {
                const double surfaceTemperature = columns.surfaceTemperatureKelvin[cellIndex];
                const double potentialRate = potentialEvaporationMetersPerSecond[cellIndex];
                const auto cryosphere = columnClimate::evaluateTerrestrialCryosphereEquilibrium(
                    surfaceTemperature, grossRate, potentialRate);
                erosionClimateOut->equilibriumSnowIceFraction[cellIndex] = cryosphere.equilibriumSnowIceFraction;
                erosionClimateOut->equilibriumGlacierFraction[cellIndex] = cryosphere.equilibriumGlacierFraction;
                erosionClimateOut->snowfallMassBalanceMetersPerSecond[cellIndex] =
                    cryosphere.netSnowfallMassBalanceMetersPerSecond;
            }
        }
        erosionClimateOut->valid = true;
    }
    const auto subBoilingSignature = stepClimateCache != nullptr
                                         ? columnClimate::computeActiveOceanMaskSignatureFromMask(subBoilingMask)
                                         : columnClimate::ActiveOceanMaskSignature{};
    if (!(totalGrossWeight > 0.0)) {
        if (stepClimateCache != nullptr) {
            stepClimateCache->normalizedPrecipitationWeights.assign(cellCount, 0.0);
            stepClimateCache->precipitationSubBoilingCellCount = subBoilingSignature.activeCellCount;
            stepClimateCache->precipitationSubBoilingMaskHash = subBoilingSignature.maskHash;
            stepClimateCache->hasNormalizedPrecipitationWeights = true;
        }
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            if (subBoilingMask[cellIndex] != 0U) {
                const double share = std::max(grid.cellAreasSquareMeters[cellIndex], 0.0) / totalSubBoilingArea;
                routedColumnWaterMassInOut[cellIndex] += totalPrecipitableWaterMassKilograms * share;
                if (stepClimateCache != nullptr) {
                    stepClimateCache->normalizedPrecipitationWeights[cellIndex] = share;
                }
            }
        }
        return;
    }

    // Dimensionless Budyko (1974) aridity closure (P_gross - w * E_pot_scaled): arid basins act as net evaporative
    // sources (0.0 net rain), leaving arid sub-zero basins bone dry while conserving 100% of condensed water mass.
    const bool uniformInsolation = columns.parameters.uniformInsolationControl;
    const double meanPrecipitationFlux = totalPrecipitableWaterMassKilograms / totalSubBoilingArea;
    thread_local std::vector<double> netPrecipitationWeight;
    netPrecipitationWeight.assign(cellCount, 0.0);
    world::CompensatedSum netWeightSum{};
    if (!uniformInsolation && meanPotentialEvaporationMetersPerSecond > 0.0) {
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            if (subBoilingMask[cellIndex] == 0U) {
                continue;
            }
            const double area = std::max(grid.cellAreasSquareMeters[cellIndex], 1.0);
            const double grossMass =
                totalPrecipitableWaterMassKilograms * (grossPrecipitationWeight[cellIndex] / totalGrossWeight);
            const double scaledEvaporativeDemandMass =
                area * meanPrecipitationFlux *
                (potentialEvaporationMetersPerSecond[cellIndex] / meanPotentialEvaporationMetersPerSecond);
            const double netContribution =
                std::max(0.0, grossMass - budykoAridityEvaporativeDemandWeight * scaledEvaporativeDemandMass);
            if (netContribution > 0.0) {
                netPrecipitationWeight[cellIndex] = netContribution;
                world::accumulate(netWeightSum, netContribution);
            }
        }
    }

    const double totalNetWeight = world::combined(netWeightSum);
    const bool useAridityFilteredWeights = totalNetWeight > 0.0;
    const double denominator = useAridityFilteredWeights ? totalNetWeight : totalGrossWeight;
    const auto& finalWeights = useAridityFilteredWeights ? netPrecipitationWeight : grossPrecipitationWeight;
    if (stepClimateCache != nullptr) {
        stepClimateCache->normalizedPrecipitationWeights.assign(cellCount, 0.0);
        stepClimateCache->precipitationSubBoilingCellCount = subBoilingSignature.activeCellCount;
        stepClimateCache->precipitationSubBoilingMaskHash = subBoilingSignature.maskHash;
        stepClimateCache->hasNormalizedPrecipitationWeights = true;
    }
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        if (finalWeights[cellIndex] > 0.0) {
            const double normalizedWeight = finalWeights[cellIndex] / denominator;
            routedColumnWaterMassInOut[cellIndex] += totalPrecipitableWaterMassKilograms * normalizedWeight;
            if (stepClimateCache != nullptr) {
                stepClimateCache->normalizedPrecipitationWeights[cellIndex] = normalizedWeight;
            }
        }
    }
}

} // namespace derivean::simulation::columnHydrosphere::detail
