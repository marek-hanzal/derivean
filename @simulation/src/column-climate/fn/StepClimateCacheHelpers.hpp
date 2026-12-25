#pragma once

#include "column-climate/constant/ColumnClimateConstants.hpp"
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

struct ActiveOceanMaskSignature {
    std::uint32_t activeCellCount = 0U;
    std::uint64_t maskHash = 0U;

    [[nodiscard]] bool operator==(const ActiveOceanMaskSignature&) const noexcept = default;
};

// Deterministic FNV-1a 64-bit signature of an already-built binary active-ocean mask.
[[nodiscard]] inline ActiveOceanMaskSignature computeActiveOceanMaskSignatureFromMask(
    std::span<const std::uint8_t> activeOceanMask) noexcept {
    constexpr std::uint64_t offsetBasis = 14695981039346656037ULL;
    constexpr std::uint64_t prime = 1099511628211ULL;
    std::uint64_t hash = offsetBasis;
    std::uint32_t activeCount = 0U;
    for (const std::uint8_t flag : activeOceanMask) {
        const std::uint8_t bit = flag != 0U ? 1U : 0U;
        activeCount += bit;
        hash ^= static_cast<std::uint64_t>(bit);
        hash *= prime;
    }
    return ActiveOceanMaskSignature{.activeCellCount = activeCount, .maskHash = hash};
}

// Computes the exact active-ocean mask signature matching EvaluatePlanetaryOceanCirculation so intra-step cache
// reuse invalidates immediately whenever even a single ocean cell turns dry, freezes out, or boils.
[[nodiscard]] inline ActiveOceanMaskSignature computeActiveOceanMaskSignature(
    const planetColumns::PlanetColumns& columns, double meanSurfaceTemperatureKelvin) noexcept {
    constexpr std::uint64_t offsetBasis = 14695981039346656037ULL;
    constexpr std::uint64_t prime = 1099511628211ULL;
    std::uint64_t hash = offsetBasis;
    std::uint32_t activeCount = 0U;
    if (!columns.grid || columns.columnCount() == 0U) {
        return ActiveOceanMaskSignature{.activeCellCount = 0U, .maskHash = hash};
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
        const std::uint8_t bit = activeOcean ? 1U : 0U;
        activeCount += bit;
        hash ^= static_cast<std::uint64_t>(bit);
        hash *= prime;
    }
    return ActiveOceanMaskSignature{.activeCellCount = activeCount, .maskHash = hash};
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
