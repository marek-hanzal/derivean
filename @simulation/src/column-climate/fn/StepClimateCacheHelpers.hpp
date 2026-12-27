#pragma once

#include "column-climate/constant/ColumnClimateConstants.hpp"
#include "column-climate/schema/ActiveOceanMaskSignature.hpp"
#include "column-climate/schema/StepClimateTransferCache.hpp"
#include "column-hydrosphere/constant/OceanWindWaveConstants.hpp"
#include "column-hydrosphere/fn/EvaluateHydrologicBoilingMask.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <span>
#include <vector>

namespace derivean::simulation::columnClimate {

inline constexpr double stepClimateCacheTemperatureToleranceKelvin = 2.0;
inline constexpr double stepClimateCacheRelativePressureTolerance = 0.02;
inline constexpr double stepClimateCacheElevationToleranceMeters = 100.0;
inline constexpr double stepClimateCacheVegetationDensityToleranceKilogramsPerSquareMeter = 0.05;

[[nodiscard]] inline bool isStepClimateTemperatureWithinTolerance(double currentTemperatureKelvin,
                                                                  double cachedTemperatureKelvin) noexcept {
    return std::abs(currentTemperatureKelvin - cachedTemperatureKelvin) < stepClimateCacheTemperatureToleranceKelvin;
}

[[nodiscard]] inline bool isStepClimatePressureWithinTolerance(double currentPressurePascals,
                                                               double cachedPressurePascals) noexcept {
    return std::abs(currentPressurePascals - cachedPressurePascals) <=
           stepClimateCacheRelativePressureTolerance * std::max(currentPressurePascals, 1.0);
}

// Deterministic FNV-1a 64-bit signature of an already-built binary mask (e.g. sub-boiling surface mask).
[[nodiscard]] inline ActiveOceanMaskSignature computeActiveOceanMaskSignatureFromMask(
    std::span<const std::uint8_t> binaryMask) noexcept {
    constexpr std::uint64_t offsetBasis = 14695981039346656037ULL;
    constexpr std::uint64_t prime = 1099511628211ULL;
    std::uint64_t hash = offsetBasis;
    std::uint32_t activeCount = 0U;
    for (const std::uint8_t flag : binaryMask) {
        const std::uint8_t bit = flag != 0U ? 1U : 0U;
        activeCount += bit;
        hash ^= static_cast<std::uint64_t>(bit);
        hash *= prime;
    }
    return ActiveOceanMaskSignature{.activeCellCount = activeCount, .maskHash = hash};
}

// Computes the exact active-ocean, wind-exposed open-water, and quantized sea-ice mask signature matching
// EvaluateTwoDimensionalSurfaceWind and EvaluatePlanetaryOceanCirculation so intra-step cache reuse invalidates
// immediately whenever even a single ocean cell turns dry, boils, or changes sea-ice cover.
[[nodiscard]] inline ActiveOceanMaskSignature computeActiveOceanMaskSignature(
    const planetColumns::PlanetColumns& columns, double meanSurfaceTemperatureKelvin) noexcept {
    constexpr std::uint64_t offsetBasis = 14695981039346656037ULL;
    constexpr std::uint64_t prime = 1099511628211ULL;
    std::uint64_t activeHash = offsetBasis;
    std::uint64_t openOceanHash = offsetBasis;
    std::uint64_t activeIceHash = offsetBasis;
    std::uint32_t activeCount = 0U;
    std::uint32_t openOceanCount = 0U;
    if (!columns.grid || columns.columnCount() == 0U) {
        return ActiveOceanMaskSignature{
            .activeCellCount = 0U,
            .maskHash = activeHash,
            .openOceanCellCount = 0U,
            .openOceanMaskHash = openOceanHash,
            .activeOceanIceHash = activeIceHash,
        };
    }
    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();
    const bool atmosphereActive =
        columns.parameters.enableAtmosphere && columns.atmosphere.surfacePressurePascals > 0.0;
    const double boilingThresholdKelvin = atmosphereActive
                                              ? columnHydrosphere::detail::computeEffectiveLocalBoilingThresholdKelvin(
                                                    columns, meanSurfaceTemperatureKelvin)
                                              : 0.0;
    constexpr double waterDensity = planetColumns::referenceWaterDensityKilogramsPerCubicMeter;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double area = std::max(grid.cellAreasSquareMeters[cellIndex], 0.0);
        const double depth = (area > 0.0 && columns.waterMassKilograms[cellIndex] > 0.0)
                                 ? (columns.waterMassKilograms[cellIndex] / (area * waterDensity))
                                 : 0.0;
        const bool activeOcean =
            (depth > minimumActiveOceanDepthMeters) &&
            !columnHydrosphere::detail::isColumnMoltenOrSupercritical(columns, cellIndex) &&
            !(boilingThresholdKelvin > 0.0 && columns.surfaceTemperatureKelvin[cellIndex] > boilingThresholdKelvin);
        const double seaIceCover = cellIndex < columns.surfaceIceFraction.size()
                                       ? std::clamp(columns.surfaceIceFraction[cellIndex], 0.0, 1.0)
                                       : 0.0;
        const bool openWater = (depth > columnHydrosphere::minimumOceanWaveWaterDepthMeters) &&
                               (seaIceCover < columnHydrosphere::packIceWindFetchBlockingFraction);
        const std::uint8_t activeBit = activeOcean ? 1U : 0U;
        const std::uint8_t openBit = openWater ? 1U : 0U;
        const std::uint8_t quantizedIce =
            activeOcean ? static_cast<std::uint8_t>(std::lround(seaIceCover * 50.0)) : 255U;

        activeCount += activeBit;
        activeHash ^= static_cast<std::uint64_t>(activeBit);
        activeHash *= prime;

        openOceanCount += openBit;
        openOceanHash ^= static_cast<std::uint64_t>(openBit);
        openOceanHash *= prime;

        activeIceHash ^= static_cast<std::uint64_t>(quantizedIce);
        activeIceHash *= prime;
    }
    return ActiveOceanMaskSignature{
        .activeCellCount = activeCount,
        .maskHash = activeHash,
        .openOceanCellCount = openOceanCount,
        .openOceanMaskHash = openOceanHash,
        .activeOceanIceHash = activeIceHash,
    };
}

[[nodiscard]] inline bool canReuseCachedSurfaceWind(const StepClimateTransferCache* stepClimateCache,
                                                    const planetColumns::PlanetColumns& columns,
                                                    const ActiveOceanMaskSignature& currentSignature,
                                                    double currentMeanSurfaceTemperatureKelvin,
                                                    double currentSurfacePressurePascals) noexcept {
    if (stepClimateCache == nullptr || !columns.grid || !stepClimateCache->hasSurfaceWindField) {
        return false;
    }
    const std::uint32_t cellCount = columns.columnCount();
    const std::size_t edgeCount = columns.edgeCount();
    if (stepClimateCache->surfaceWindField.windSpeedTenMetersPerSecond.size() != cellCount ||
        stepClimateCache->surfaceWindField.atmosphericEdgeFluxCubicMetersPerSecond.size() != edgeCount ||
        stepClimateCache->windElevationMeters.size() != cellCount ||
        stepClimateCache->windVegetationCarbonMassKilograms.size() != cellCount ||
        stepClimateCache->windBiosphereEnabled != columns.parameters.enableBiosphere) {
        return false;
    }
    const std::uint32_t cachedActiveOceanCount = stepClimateCache->windOceanSignature.activeCellCount;
    const std::uint32_t oceanCellDelta = (currentSignature.activeCellCount > cachedActiveOceanCount)
                                             ? (currentSignature.activeCellCount - cachedActiveOceanCount)
                                             : (cachedActiveOceanCount - currentSignature.activeCellCount);
    const bool oceanCoverageMatches = (static_cast<std::size_t>(oceanCellDelta) * 50U) <= cellCount;
    const bool openOceanMatches =
        (currentSignature.openOceanCellCount == stepClimateCache->windOceanSignature.openOceanCellCount) &&
        (currentSignature.openOceanMaskHash == stepClimateCache->windOceanSignature.openOceanMaskHash);
    if (!oceanCoverageMatches || !openOceanMatches ||
        !isStepClimatePressureWithinTolerance(currentSurfacePressurePascals,
                                              stepClimateCache->windSurfacePressurePascals) ||
        !isStepClimateTemperatureWithinTolerance(currentMeanSurfaceTemperatureKelvin,
                                                 stepClimateCache->windMeanSurfaceTemperatureKelvin)) {
        return false;
    }
    const auto& grid = *columns.grid;
    const double* cachedElevation = stepClimateCache->windElevationMeters.data();
    const double* cachedVegetationMass = stepClimateCache->windVegetationCarbonMassKilograms.data();
    const bool biosphereEnabled = columns.parameters.enableBiosphere;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        if (std::abs(columns.elevationMeters[cellIndex] - cachedElevation[cellIndex]) >
            stepClimateCacheElevationToleranceMeters) {
            return false;
        }
        if (biosphereEnabled) {
            const double maximumVegetationMassDelta =
                stepClimateCacheVegetationDensityToleranceKilogramsPerSquareMeter *
                std::max(grid.cellAreasSquareMeters[cellIndex], 1.0);
            if (std::abs(columns.vegetationCarbonMassKilograms[cellIndex] - cachedVegetationMass[cellIndex]) >
                maximumVegetationMassDelta) {
                return false;
            }
        }
    }
    return true;
}

[[nodiscard]] inline bool canReuseCachedOceanCirculation(const StepClimateTransferCache* stepClimateCache,
                                                         std::uint32_t cellCount,
                                                         const ActiveOceanMaskSignature& currentSignature,
                                                         double currentMeanSurfaceTemperatureKelvin,
                                                         double currentSurfacePressurePascals) noexcept {
    if (stepClimateCache == nullptr || !stepClimateCache->hasOceanCirculationField ||
        stepClimateCache->oceanCirculationField.activeOceanMask.size() != cellCount ||
        stepClimateCache->windGeneration == 0U ||
        stepClimateCache->oceanWindGeneration != stepClimateCache->windGeneration) {
        return false;
    }
    return (currentSignature == stepClimateCache->oceanSignature) &&
           isStepClimateTemperatureWithinTolerance(currentMeanSurfaceTemperatureKelvin,
                                                   stepClimateCache->oceanMeanSurfaceTemperatureKelvin) &&
           isStepClimatePressureWithinTolerance(currentSurfacePressurePascals,
                                                stepClimateCache->oceanSurfacePressurePascals);
}

inline void recordCachedSurfaceWind(StepClimateTransferCache& stepClimateCache,
                                    const planetColumns::PlanetColumns& columns,
                                    const TwoDimensionalSurfaceWindField& windField,
                                    const ActiveOceanMaskSignature& oceanSignature, double meanSurfaceTemperatureKelvin,
                                    double surfacePressurePascals) {
    stepClimateCache.surfaceWindField = windField;
    stepClimateCache.windElevationMeters.assign(columns.elevationMeters.begin(), columns.elevationMeters.end());
    stepClimateCache.windVegetationCarbonMassKilograms.assign(columns.vegetationCarbonMassKilograms.begin(),
                                                              columns.vegetationCarbonMassKilograms.end());
    stepClimateCache.windBiosphereEnabled = columns.parameters.enableBiosphere;
    stepClimateCache.windMeanSurfaceTemperatureKelvin = meanSurfaceTemperatureKelvin;
    stepClimateCache.windSurfacePressurePascals = surfacePressurePascals;
    stepClimateCache.windOceanSignature = oceanSignature;
    stepClimateCache.hasSurfaceWindField = true;
    ++stepClimateCache.windGeneration;
    if (stepClimateCache.hasOceanCirculationField &&
        (stepClimateCache.oceanSignature != oceanSignature ||
         !isStepClimateTemperatureWithinTolerance(meanSurfaceTemperatureKelvin,
                                                  stepClimateCache.oceanMeanSurfaceTemperatureKelvin) ||
         !isStepClimatePressureWithinTolerance(surfacePressurePascals, stepClimateCache.oceanSurfacePressurePascals))) {
        stepClimateCache.hasOceanCirculationField = false;
    }
}

inline void recordCachedOceanCirculation(StepClimateTransferCache& stepClimateCache,
                                         const PlanetaryOceanCirculationField& oceanField,
                                         const ActiveOceanMaskSignature& oceanSignature,
                                         double meanSurfaceTemperatureKelvin, double surfacePressurePascals,
                                         bool pairedWithCachedWind) {
    stepClimateCache.oceanCirculationField = oceanField;
    stepClimateCache.oceanSignature = oceanSignature;
    stepClimateCache.oceanMeanSurfaceTemperatureKelvin = meanSurfaceTemperatureKelvin;
    stepClimateCache.oceanSurfacePressurePascals = surfacePressurePascals;
    stepClimateCache.oceanWindGeneration = pairedWithCachedWind ? stepClimateCache.windGeneration : 0U;
    stepClimateCache.hasOceanCirculationField = pairedWithCachedWind && (stepClimateCache.windGeneration > 0U);
}

// Safely packs a double solver solution into a committed PlanetColumns float warm-start vector, guaranteeing finite
// values (and non-negativity when clampNonNegative is true) for strict state validation and exact replay parity.
inline void commitFloatWarmStartVector(std::span<const double> sourceValues, std::vector<float>& targetFloatWarmStart,
                                       bool clampNonNegative) {
    const std::size_t cellCount = sourceValues.size();
    targetFloatWarmStart.resize(cellCount);
    for (std::size_t index = 0U; index < cellCount; ++index) {
        const double rawValue = sourceValues[index];
        float packedValue = 0.0F;
        if (std::isfinite(rawValue)) {
            const float narrowed = static_cast<float>(rawValue);
            if (std::isfinite(narrowed) && (!clampNonNegative || narrowed >= 0.0F)) {
                packedValue = narrowed;
            }
        }
        targetFloatWarmStart[index] = packedValue;
    }
}

} // namespace derivean::simulation::columnClimate
