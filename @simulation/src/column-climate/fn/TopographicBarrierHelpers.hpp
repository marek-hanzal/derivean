#pragma once

#include "column-climate/constant/ColumnClimateConstants.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <span>

namespace derivean::simulation::columnClimate::detail {

// Symmetric edge barometric topographic barrier attenuation exp(-max(0, max(z_a, z_b) - z_sea - 500 m) / H_barrier)
// clamped to [minimumAttenuation, 1.0] (Peixoto & Oort 1992; Smith & Barstad 2004). Endpoint-swap invariance
// preserves strict M-matrix positivity and exact mass/energy conservation without double-penalizing coastal steps.
[[nodiscard]] inline double evaluateTopographicBarrierAttenuation(double firstElevationMeters,
                                                                  double secondElevationMeters,
                                                                  double seaLevelReferenceMeters,
                                                                  double barrierHeightScaleMeters,
                                                                  double minimumAttenuation) noexcept {
    const double barrierHeightMeters =
        std::max(0.0, std::max(firstElevationMeters, secondElevationMeters) - seaLevelReferenceMeters -
                          topographicBarrierLowlandOffsetMeters);
    if (!(barrierHeightMeters > 0.0)) {
        return 1.0;
    }
    const double exponent = -(barrierHeightMeters / std::max(barrierHeightScaleMeters, 1.0));
    if (!std::isfinite(exponent)) {
        return minimumAttenuation;
    }
    return std::clamp(std::exp(exponent), minimumAttenuation, 1.0);
}

[[nodiscard]] inline double evaluateMoistureTopographicBarrierAttenuation(double firstElevationMeters,
                                                                          double secondElevationMeters,
                                                                          double seaLevelReferenceMeters,
                                                                          bool isotropicControl) noexcept {
    if (isotropicControl) {
        return 1.0;
    }
    return evaluateTopographicBarrierAttenuation(firstElevationMeters, secondElevationMeters, seaLevelReferenceMeters,
                                                 moistureTopographicBarrierHeightScaleMeters,
                                                 moistureTopographicBarrierMinimumAttenuation);
}

[[nodiscard]] inline double evaluateThermalEdgeDiffusionScale(double baroclinicThermalEdgeDiffusivityScale,
                                                              double firstElevationMeters, double secondElevationMeters,
                                                              double seaLevelReferenceMeters,
                                                              bool uniformInsolationControl) noexcept {
    if (uniformInsolationControl) {
        return 1.0;
    }
    return baroclinicThermalEdgeDiffusivityScale *
           evaluateTopographicBarrierAttenuation(firstElevationMeters, secondElevationMeters, seaLevelReferenceMeters,
                                                 thermalTopographicBarrierHeightScaleMeters,
                                                 thermalTopographicBarrierMinimumAttenuation);
}

// Deterministic solid-angle-weighted deep-ocean sea-level datum [m] over sub-boiling columns (bitwise 1T == NT).
[[nodiscard]] inline double computeSubBoilingOceanSeaLevelReferenceMeters(
    const planetColumns::PlanetColumns& columns, std::span<const double> airSurfaceElevationMeters,
    std::span<const std::uint8_t> subBoilingMask, core::WorkQueue* workQueue) {
    if (!columns.grid || columns.columnCount() == 0U || airSurfaceElevationMeters.size() != columns.columnCount()) {
        return 0.0;
    }
    const auto& grid = *columns.grid;
    const std::size_t cellCount = columns.columnCount();
    const std::size_t chunkSize = planetColumns::chooseDeterministicColumnChunkSize(cellCount);
    const std::size_t chunkCount = planetColumns::computeDeterministicChunkCount(cellCount, chunkSize);
    planetColumns::DeterministicChunkBuffer<double> chunkSolidAngle(chunkCount, 0.0);
    planetColumns::DeterministicChunkBuffer<double> chunkWeightedElevation(chunkCount, 0.0);
    double* solidAnglePointer = chunkSolidAngle.data();
    double* weightedElevationPointer = chunkWeightedElevation.data();

    const bool useFullMask = subBoilingMask.empty();
    constexpr double waterDensity = planetColumns::referenceWaterDensityKilogramsPerCubicMeter;
    planetColumns::dispatchDeterministicChunks(
        cellCount, chunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            world::CompensatedSum localSolidAngle{};
            world::CompensatedSum localWeightedElevation{};
            for (std::size_t index = beginIndex; index < endIndex; ++index) {
                if (!useFullMask && subBoilingMask[index] == 0U) {
                    continue;
                }
                const double cellArea = std::max(grid.cellAreasSquareMeters[index], 0.0);
                const double waterDepthMeters = (cellArea > 0.0 && columns.waterMassKilograms[index] > 0.0)
                                                    ? (columns.waterMassKilograms[index] / (cellArea * waterDensity))
                                                    : 0.0;
                if (waterDepthMeters > minimumActiveOceanDepthMeters) {
                    const double solidAngle = grid.cellSolidAnglesSteradians[index];
                    world::accumulate(localSolidAngle, solidAngle);
                    world::accumulate(localWeightedElevation, solidAngle * airSurfaceElevationMeters[index]);
                }
            }
            solidAnglePointer[chunkIndex] = world::combined(localSolidAngle);
            weightedElevationPointer[chunkIndex] = world::combined(localWeightedElevation);
        });

    const double totalSolidAngle = planetColumns::sumDeterministicChunkTotals(chunkSolidAngle.span());
    const double totalWeightedElevation = planetColumns::sumDeterministicChunkTotals(chunkWeightedElevation.span());
    return (totalSolidAngle > 0.0 && std::isfinite(totalWeightedElevation)) ? (totalWeightedElevation / totalSolidAngle)
                                                                            : 0.0;
}

} // namespace derivean::simulation::columnClimate::detail
