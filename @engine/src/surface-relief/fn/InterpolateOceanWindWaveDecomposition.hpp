#pragma once

#include "surface-relief/schema/OceanAndSeaIceSurfaceDecomposition.hpp"
#include "surface-relief/schema/SurfaceHydrosphereReliefFields.hpp"

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>

namespace derivean::engine::surfaceExplorer {

[[nodiscard]] inline bool hasHydrosphereOceanWindWaveFields(const SurfaceHydrosphereReliefFields& hydrosphere,
                                                            std::size_t expectedCellCount) noexcept {
    return expectedCellCount > 0U && hydrosphere.cellOceanSignificantWaveHeightMeters.size() == expectedCellCount &&
           hydrosphere.cellOceanPeakWavePeriodSeconds.size() == expectedCellCount &&
           hydrosphere.cellOceanWindDirectionX.size() == expectedCellCount &&
           hydrosphere.cellOceanWindDirectionY.size() == expectedCellCount &&
           hydrosphere.cellOceanWindDirectionZ.size() == expectedCellCount;
}

inline void populateOceanWindWaveDecomposition(const SurfaceHydrosphereReliefFields& hydrosphere,
                                               const std::array<std::uint32_t, 3U>& vertexCellIndices,
                                               const std::array<double, 3U>& barycentricWeights, double wetWeightSum,
                                               double wetDomainWeight, double localIceFraction,
                                               OceanAndSeaIceSurfaceDecomposition& decompositionInOut) noexcept {
    static_cast<void>(localIceFraction);
    const std::size_t cellCount = hydrosphere.cellWaterDepthMeters.size();
    if (!hasHydrosphereOceanWindWaveFields(hydrosphere, cellCount) || !(wetWeightSum > 1.0e-9)) {
        return;
    }
    // Column significant wave heights already include single-pass [0.65, 0.85] marginal sea-ice wind damping from
    // evaluatePlanetaryOceanWindAndFetch; interpolate directly across wet vertices without re-damping.
    double weightedSignificantHeight = 0.0;
    double weightedPeriodNumerator = 0.0;
    double weightedHeightDenominator = 0.0;
    glm::dvec3 weightedDirection{0.0};
    for (std::size_t corner = 0U; corner < 3U; ++corner) {
        const std::uint32_t cellIndex = vertexCellIndices[corner];
        if (cellIndex >= cellCount || !(hydrosphere.cellWaterDepthMeters[cellIndex] > 0.0f)) {
            continue;
        }
        const double weight = std::max(0.0, barycentricWeights[corner]);
        const double height =
            std::max(0.0, static_cast<double>(hydrosphere.cellOceanSignificantWaveHeightMeters[cellIndex]));
        const double period = std::max(0.0, static_cast<double>(hydrosphere.cellOceanPeakWavePeriodSeconds[cellIndex]));
        weightedSignificantHeight += weight * height;
        if (height > 1.0e-5 && period > 0.0) {
            const double energyWeight = weight * height;
            weightedPeriodNumerator += energyWeight * period;
            weightedHeightDenominator += energyWeight;
            weightedDirection += energyWeight * glm::dvec3{hydrosphere.cellOceanWindDirectionX[cellIndex],
                                                           hydrosphere.cellOceanWindDirectionY[cellIndex],
                                                           hydrosphere.cellOceanWindDirectionZ[cellIndex]};
        }
    }
    const double localSignificantHeight = (weightedSignificantHeight / wetWeightSum) * wetDomainWeight;
    if (!(localSignificantHeight > 1.0e-4) || !(weightedHeightDenominator > 1.0e-9)) {
        return;
    }
    const double directionLength = glm::length(weightedDirection);
    const glm::dvec3 normalizedDirection =
        directionLength > 1.0e-9 ? (weightedDirection / directionLength) : glm::dvec3{1.0, 0.0, 0.0};
    decompositionInOut.oceanSignificantWaveHeightMeters = static_cast<float>(localSignificantHeight);
    decompositionInOut.oceanPeakWavePeriodSeconds =
        static_cast<float>(weightedPeriodNumerator / weightedHeightDenominator);
    decompositionInOut.oceanSurfaceGravityMetersPerSecondSquared =
        static_cast<float>(std::max(hydrosphere.surfaceGravityMetersPerSecondSquared, 0.1));
    decompositionInOut.oceanDominantWaveDirectionUnit = glm::vec3(normalizedDirection);
}

inline void populateNearestCellOceanWindWaveDecomposition(
    const SurfaceHydrosphereReliefFields& hydrosphere, std::size_t cellIndex, double localIceFraction,
    OceanAndSeaIceSurfaceDecomposition& decompositionInOut) noexcept {
    static_cast<void>(localIceFraction);
    const std::size_t cellCount = hydrosphere.cellWaterDepthMeters.size();
    if (!hasHydrosphereOceanWindWaveFields(hydrosphere, cellCount) || cellIndex >= cellCount) {
        return;
    }
    const double height =
        std::max(0.0, static_cast<double>(hydrosphere.cellOceanSignificantWaveHeightMeters[cellIndex]));
    const double period = std::max(0.0, static_cast<double>(hydrosphere.cellOceanPeakWavePeriodSeconds[cellIndex]));
    if (!(height > 1.0e-4) || !(period > 0.0)) {
        return;
    }
    decompositionInOut.oceanSignificantWaveHeightMeters = static_cast<float>(height);
    decompositionInOut.oceanPeakWavePeriodSeconds = static_cast<float>(period);
    decompositionInOut.oceanSurfaceGravityMetersPerSecondSquared =
        static_cast<float>(std::max(hydrosphere.surfaceGravityMetersPerSecondSquared, 0.1));
    decompositionInOut.oceanDominantWaveDirectionUnit = {
        hydrosphere.cellOceanWindDirectionX[cellIndex],
        hydrosphere.cellOceanWindDirectionY[cellIndex],
        hydrosphere.cellOceanWindDirectionZ[cellIndex],
    };
}

} // namespace derivean::engine::surfaceExplorer
