#pragma once

#include "regional-landscape/constant/RegionalLandscapeConstants.hpp"
#include "regional-landscape/schema/RegionalSolverWorkspace.hpp"

#include <algorithm>
#include <array>
#include <cstdint>

namespace derivean::engine::regionalLandscape {

// Separable local box average (radius = localMassRedistributionHalfWindowCells = 10 cells -> 21x21 window, ~10.3 km)
// of rawErosionalDelta = elevation - (macroElevation + smoothMacroDelta) - constructiveVolcanicDelta weighted by
// dryLandRedistributionMask. Excluding smoothMacroDelta preserves the Farin (1986) cubic Hermite macro shape while
// removing net tectonic uplift/incision drift so each Voronoi column preserves its authoritative column mass with
// interfluves above H_L6 and valleys incised below H_L6. Local PDE stencils fit inside the 22-cell apron margin, while
// tile-wide drainage/lake accumulation leaves a small bounded seam difference verified in RegionalLandscapeTests.hpp.
inline void applyCausalLocalMassConservingRedistribution(std::uint32_t gridSide,
                                                         RegionalSolverWorkspace& workspace) noexcept {
    if (gridSide == 0U) {
        return;
    }
    constexpr std::uint32_t windowRadius = localMassRedistributionHalfWindowCells;
    const auto& physicalInputs = workspace.physicalInputs;
    auto& elevationMeters = workspace.elevationMeters;
    auto& horizontalWeightedDelta = workspace.redistributionWeightedDeltaBuffer;
    auto& horizontalWeight = workspace.redistributionWeightBuffer;

    // Pass 1: exact per-node horizontal window summation (no prefix-sum cancellation drift across shifted tiles).
    for (std::uint32_t rowIndex = 0U; rowIndex < gridSide; ++rowIndex) {
        const std::uint32_t rowBase = rowIndex * gridSide;
        for (std::uint32_t columnIndex = 0U; columnIndex < gridSide; ++columnIndex) {
            const std::uint32_t columnBegin = columnIndex > windowRadius ? (columnIndex - windowRadius) : 0U;
            const std::uint32_t columnEnd = std::min(gridSide - 1U, columnIndex + windowRadius);
            double weightedDeltaSum = 0.0;
            double weightSum = 0.0;
            for (std::uint32_t sampleColumn = columnBegin; sampleColumn <= columnEnd; ++sampleColumn) {
                const std::uint32_t sampleIndex = rowBase + sampleColumn;
                const RegionalNodePhysicalInputs& sampleInputs = physicalInputs[sampleIndex];
                const double sampleMask = static_cast<double>(sampleInputs.dryLandRedistributionMask);
                if (sampleMask > 0.0) {
                    const double rawErosionalDelta = static_cast<double>(elevationMeters[sampleIndex]) -
                                                     (static_cast<double>(sampleInputs.macroElevationMeters) +
                                                      static_cast<double>(sampleInputs.smoothMacroDeltaMeters)) -
                                                     static_cast<double>(sampleInputs.constructiveVolcanicDeltaMeters);
                    weightedDeltaSum += sampleMask * rawErosionalDelta;
                    weightSum += sampleMask;
                }
            }
            const std::uint32_t nodeIndex = rowBase + columnIndex;
            horizontalWeightedDelta[nodeIndex] = weightedDeltaSum;
            horizontalWeight[nodeIndex] = weightSum;
        }
    }

    // Pass 2: cache-friendly row-major vertical window summation and dry-land mass-conserving zero-mean shift.
    std::array<double, regionalTileGridSide> rowWeightedDeltaSum{};
    std::array<double, regionalTileGridSide> rowWeightSum{};
    const bool fitsStackRowBuffer = gridSide <= regionalTileGridSide;
    for (std::uint32_t rowIndex = 0U; rowIndex < gridSide; ++rowIndex) {
        const std::uint32_t rowBegin = rowIndex > windowRadius ? (rowIndex - windowRadius) : 0U;
        const std::uint32_t rowEnd = std::min(gridSide - 1U, rowIndex + windowRadius);
        const std::uint32_t rowBase = rowIndex * gridSide;
        if (fitsStackRowBuffer) {
            std::fill(rowWeightedDeltaSum.begin(), rowWeightedDeltaSum.begin() + gridSide, 0.0);
            std::fill(rowWeightSum.begin(), rowWeightSum.begin() + gridSide, 0.0);
            for (std::uint32_t sampleRow = rowBegin; sampleRow <= rowEnd; ++sampleRow) {
                const std::uint32_t sampleRowBase = sampleRow * gridSide;
                for (std::uint32_t columnIndex = 0U; columnIndex < gridSide; ++columnIndex) {
                    rowWeightedDeltaSum[columnIndex] += horizontalWeightedDelta[sampleRowBase + columnIndex];
                    rowWeightSum[columnIndex] += horizontalWeight[sampleRowBase + columnIndex];
                }
            }
            for (std::uint32_t columnIndex = 0U; columnIndex < gridSide; ++columnIndex) {
                const std::uint32_t nodeIndex = rowBase + columnIndex;
                const double nodeMask = static_cast<double>(physicalInputs[nodeIndex].dryLandRedistributionMask);
                if (nodeMask > 0.0 && rowWeightSum[columnIndex] > 1.0e-4) {
                    const double localMeanMeters = rowWeightedDeltaSum[columnIndex] / rowWeightSum[columnIndex];
                    elevationMeters[nodeIndex] = static_cast<float>(static_cast<double>(elevationMeters[nodeIndex]) -
                                                                    nodeMask * localMeanMeters);
                }
            }
        } else {
            for (std::uint32_t columnIndex = 0U; columnIndex < gridSide; ++columnIndex) {
                const std::uint32_t nodeIndex = rowBase + columnIndex;
                const double nodeMask = static_cast<double>(physicalInputs[nodeIndex].dryLandRedistributionMask);
                if (!(nodeMask > 0.0)) {
                    continue;
                }
                double totalWeightedDelta = 0.0;
                double totalWeight = 0.0;
                for (std::uint32_t sampleRow = rowBegin; sampleRow <= rowEnd; ++sampleRow) {
                    const std::uint32_t sampleIndex = sampleRow * gridSide + columnIndex;
                    totalWeightedDelta += horizontalWeightedDelta[sampleIndex];
                    totalWeight += horizontalWeight[sampleIndex];
                }
                if (totalWeight > 1.0e-4) {
                    const double localMeanMeters = totalWeightedDelta / totalWeight;
                    elevationMeters[nodeIndex] = static_cast<float>(static_cast<double>(elevationMeters[nodeIndex]) -
                                                                    nodeMask * localMeanMeters);
                }
            }
        }
    }
}

} // namespace derivean::engine::regionalLandscape
