// O(active) local Airy + Pratt bedrock elevation delta refresh for active-set surface-transport substeps, preserving
// flexural deflection and exact pairwise elevation differences while deferring the global zero-mean re-centering to
// one final full-planet pass at step completion (1T == NT bit-exact).
#pragma once

#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/ColumnIsostasy.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <span>

namespace derivean::simulation::planetColumns {

[[nodiscard]] inline double resolveIsostasyAnchorMantleTemperatureKelvin(const PlanetColumns& columns) noexcept {
    if (columns.mantleTemperatureKelvin.empty()) {
        return 1600.0;
    }
    return std::isfinite(columns.mantleTemperatureKelvin[0U]) ? columns.mantleTemperatureKelvin[0U] : 1600.0;
}

// Evaluates one column's raw uncentered Airy + Pratt equilibrium elevation [m] matching ColumnIsostasy.cpp identically.
[[nodiscard]] inline double computeColumnRawIsostaticElevationMeters(const PlanetColumns& columns,
                                                                     std::uint32_t columnIndex,
                                                                     double anchorMantleTemperatureKelvin,
                                                                     bool preserveFlexuralDeflection) noexcept {
    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = grid.totalCellCount;
    const bool hasInverseAreas = grid.cellInverseAreasPerSquareMeter.size() == cellCount;
    const double inverseArea =
        hasInverseAreas
            ? grid.cellInverseAreasPerSquareMeter[columnIndex]
            : (grid.cellAreasSquareMeters[columnIndex] > 0.0 ? (1.0 / grid.cellAreasSquareMeters[columnIndex]) : 0.0);

    constexpr double inverseWaterDensity = 1.0 / referenceWaterDensityKilogramsPerCubicMeter;
    constexpr double inverseMantleDensity = 1.0 / referenceMantleDensityKilogramsPerCubicMeter;
    constexpr double waterLoadFactor =
        referenceWaterDensityKilogramsPerCubicMeter / referenceMantleDensityKilogramsPerCubicMeter;
    constexpr double plumeExpansionFactor =
        mantleThermalExpansionCoefficientPerKelvin * isostaticCompensationDepthMeters;

    const double waterMass = columns.waterMassKilograms[columnIndex];
    const double rawWaterThickness = waterMass * inverseArea * inverseWaterDensity;
    const double effectiveWaterThickness =
        (preserveFlexuralDeflection && rawWaterThickness > 0.0)
            ? std::max(0.0, rawWaterThickness + columns.flexuralDeflectionMeters[columnIndex])
            : rawWaterThickness;
    const double continentalIceMassKilograms =
        waterMass > 0.0 ? 0.0 : std::max(0.0, columns.surfaceIceMassKilograms[columnIndex]);
    const double continentalIceDepressionMeters = continentalIceMassKilograms * inverseArea * inverseMantleDensity;
    const auto thermalProfile =
        computeColumnSubMohoThermalProfile(columns, columnIndex, columns.crustalTotalThicknessMeters[columnIndex]);
    const double plumeThermalElevationMeters =
        plumeExpansionFactor * (columns.mantleTemperatureKelvin[columnIndex] - anchorMantleTemperatureKelvin);
    return columns.crustalAiryElevationMeters[columnIndex] + plumeThermalElevationMeters -
           thermalProfile.netTotalThermalSubsidenceMeters - waterLoadFactor * effectiveWaterThickness -
           continentalIceDepressionMeters;
}

inline void captureActiveColumnRawIsostaticElevations(const PlanetColumns& columns,
                                                      std::span<const std::uint32_t> activeColumnIndices,
                                                      double anchorMantleTemperatureKelvin,
                                                      std::span<double> previousRawElevationsOut,
                                                      core::WorkQueue* workQueue) {
    const std::size_t activeCount = activeColumnIndices.size();
    if (activeCount == 0U) {
        return;
    }
    const std::size_t chunkSize = chooseDeterministicColumnChunkSize(activeCount);
    const std::uint32_t* indicesPointer = activeColumnIndices.data();
    double* rawElevationsPointer = previousRawElevationsOut.data();
    dispatchDeterministicChunks(
        activeCount, chunkSize, workQueue, [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
            for (std::size_t activePosition = beginIndex; activePosition < endIndex; ++activePosition) {
                const std::uint32_t columnIndex = indicesPointer[activePosition];
                rawElevationsPointer[columnIndex] =
                    computeColumnRawIsostaticElevationMeters(columns, columnIndex, anchorMantleTemperatureKelvin, true);
            }
        });
}

inline void refreshActiveColumnBedrockElevationsFromDelta(PlanetColumns& columns,
                                                          std::span<const std::uint32_t> activeColumnIndices,
                                                          double anchorMantleTemperatureKelvin,
                                                          std::span<double> previousRawElevationsInOut,
                                                          core::WorkQueue* workQueue) {
    const std::size_t activeCount = activeColumnIndices.size();
    if (activeCount == 0U) {
        return;
    }
    const std::size_t chunkSize = chooseDeterministicColumnChunkSize(activeCount);
    const std::uint32_t* indicesPointer = activeColumnIndices.data();
    double* rawElevationsPointer = previousRawElevationsInOut.data();
    double* elevationOutputPointer = columns.elevationMeters.data();
    dispatchDeterministicChunks(
        activeCount, chunkSize, workQueue, [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
            for (std::size_t activePosition = beginIndex; activePosition < endIndex; ++activePosition) {
                const std::uint32_t columnIndex = indicesPointer[activePosition];
                const double updatedRawElevation =
                    computeColumnRawIsostaticElevationMeters(columns, columnIndex, anchorMantleTemperatureKelvin, true);
                elevationOutputPointer[columnIndex] += (updatedRawElevation - rawElevationsPointer[columnIndex]);
                rawElevationsPointer[columnIndex] = updatedRawElevation;
            }
        });
}

} // namespace derivean::simulation::planetColumns
