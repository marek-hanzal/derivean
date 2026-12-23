#pragma once

#include "column-hydrosphere/constant/ColumnHydrosphereConstants.hpp"
#include "surface-relief/fn/EvaluateMagmaOceanCrust.hpp"
#include "surface-relief/schema/OceanAndSeaIceSurfaceDecomposition.hpp"
#include "surface-relief/schema/SurfaceHydrosphereReliefFields.hpp"

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>

namespace derivean::engine::surfaceExplorer {

[[nodiscard]] inline double computeHydrosphereWetDomainWeight(const SurfaceHydrosphereReliefFields& hydrosphere,
                                                              const std::array<std::uint32_t, 3U>& vertexCellIndices,
                                                              const std::array<double, 3U>& barycentricWeights,
                                                              double wetWeightSum,
                                                              double localWaterSurfaceElevationMeters) noexcept {
    // Continuous barycentric domain weight across shared Delaunay edges (zero vertical water walls or dry-pit leaks).
    double dryBelowWaterWeight = 0.0;
    for (std::size_t corner = 0U; corner < 3U; ++corner) {
        const std::uint32_t cellIndex = vertexCellIndices[corner];
        if (!(hydrosphere.cellWaterDepthMeters[cellIndex] > 0.0f)) {
            const double submergenceMeters =
                localWaterSurfaceElevationMeters - hydrosphere.cellWaterSurfaceElevationMeters[cellIndex];
            if (submergenceMeters > 0.0) {
                dryBelowWaterWeight +=
                    std::max(0.0, barycentricWeights[corner]) * magmaCrustSmoothRamp(submergenceMeters, 0.0, 1.0);
            }
        }
    }
    return magmaCrustSmoothRamp(wetWeightSum, 0.0, 0.02) *
           (1.0 - magmaCrustSmoothRamp(dryBelowWaterWeight, 0.20, 0.50));
}

[[nodiscard]] inline bool hasHydrosphereOceanWindWaveFields(const SurfaceHydrosphereReliefFields& hydrosphere,
                                                            std::size_t expectedCellCount) noexcept {
    return expectedCellCount > 0U && hydrosphere.cellOceanSignificantWaveHeightMeters.size() == expectedCellCount &&
           hydrosphere.cellOceanPeakWavePeriodSeconds.size() == expectedCellCount &&
           hydrosphere.cellOceanWindDirectionX.size() == expectedCellCount &&
           hydrosphere.cellOceanWindDirectionY.size() == expectedCellCount &&
           hydrosphere.cellOceanWindDirectionZ.size() == expectedCellCount;
}

[[nodiscard]] inline std::array<double, 3U> computeSeaIceFlexuralScaleWeights(double flexuralBreakupFraction) noexcept {
    // Smoothly shifts Voronoi floe relief weights from intact multi-scale pack ice ({0.35, 0.45, 0.20}) into
    // fractured 16 m brash/pancake floes ({0.82, 0.16, 0.02}) under Timco & Weeks (2010) wave bending failure.
    const double breakup = std::clamp(flexuralBreakupFraction, 0.0, 1.0);
    return {
        0.35 + breakup * (0.82 - 0.35),
        0.45 + breakup * (0.16 - 0.45),
        0.20 + breakup * (0.02 - 0.20),
    };
}

[[nodiscard]] inline double interpolateSeaIceFlexuralBreakupFraction(
    const SurfaceHydrosphereReliefFields& hydrosphere, const std::array<std::uint32_t, 3U>& vertexCellIndices,
    const std::array<double, 3U>& barycentricWeights, double wetWeightSum) noexcept {
    const std::size_t cellCount = hydrosphere.cellWaterDepthMeters.size();
    if (cellCount == 0U || hydrosphere.cellSeaIceFlexuralBreakupFraction.size() != cellCount ||
        !(wetWeightSum > 1.0e-9)) {
        return 0.0;
    }
    double weightedBreakup = 0.0;
    for (std::size_t corner = 0U; corner < 3U; ++corner) {
        const std::uint32_t cellIndex = vertexCellIndices[corner];
        if (cellIndex < cellCount && hydrosphere.cellWaterDepthMeters[cellIndex] > 0.0f) {
            weightedBreakup += std::max(0.0, barycentricWeights[corner]) *
                               static_cast<double>(hydrosphere.cellSeaIceFlexuralBreakupFraction[cellIndex]);
        }
    }
    return std::clamp(weightedBreakup / wetWeightSum, 0.0, 1.0);
}

[[nodiscard]] inline double interpolateWetCornerSignificantWaveHeightMeters(
    const SurfaceHydrosphereReliefFields& hydrosphere, const std::array<std::uint32_t, 3U>& vertexCellIndices,
    const std::array<double, 3U>& barycentricWeights, double wetWeightSum) noexcept {
    const std::size_t cellCount = hydrosphere.cellWaterDepthMeters.size();
    if (cellCount == 0U || hydrosphere.cellOceanSignificantWaveHeightMeters.size() != cellCount ||
        !(wetWeightSum > 1.0e-9)) {
        return 0.0;
    }
    double weightedHeight = 0.0;
    for (std::size_t corner = 0U; corner < 3U; ++corner) {
        const std::uint32_t cellIndex = vertexCellIndices[corner];
        if (cellIndex < cellCount && hydrosphere.cellWaterDepthMeters[cellIndex] > 0.0f) {
            weightedHeight +=
                std::max(0.0, barycentricWeights[corner]) *
                std::max(0.0, static_cast<double>(hydrosphere.cellOceanSignificantWaveHeightMeters[cellIndex]));
        }
    }
    return weightedHeight / wetWeightSum;
}

inline void populateOceanWindWaveDecomposition(const SurfaceHydrosphereReliefFields& hydrosphere,
                                               const std::array<std::uint32_t, 3U>& vertexCellIndices,
                                               const std::array<double, 3U>& barycentricWeights, double wetWeightSum,
                                               double wetDomainWeight,
                                               OceanAndSeaIceSurfaceDecomposition& decompositionInOut) noexcept {
    const std::size_t cellCount = hydrosphere.cellWaterDepthMeters.size();
    if (!hasHydrosphereOceanWindWaveFields(hydrosphere, cellCount) || !(wetWeightSum > 1.0e-9)) {
        return;
    }
    const bool hasPenetrationField = hydrosphere.cellMarginalIcePenetrationMeters.size() == cellCount;
    double weightedSignificantHeight = 0.0;
    double weightedPeriodNumerator = 0.0;
    double weightedHeightDenominator = 0.0;
    double weightedPenetrationMeters = 0.0;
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
        if (hasPenetrationField) {
            weightedPenetrationMeters +=
                weight * std::max(0.0, static_cast<double>(hydrosphere.cellMarginalIcePenetrationMeters[cellIndex]));
        }
        if (height > 1.0e-5 && period > 0.0) {
            const double energyWeight = weight * height;
            weightedPeriodNumerator += energyWeight * period;
            weightedHeightDenominator += energyWeight;
            weightedDirection += energyWeight * glm::dvec3{hydrosphere.cellOceanWindDirectionX[cellIndex],
                                                           hydrosphere.cellOceanWindDirectionY[cellIndex],
                                                           hydrosphere.cellOceanWindDirectionZ[cellIndex]};
        }
    }
    decompositionInOut.marginalIcePenetrationMeters =
        hasPenetrationField ? static_cast<float>(weightedPenetrationMeters / wetWeightSum) : 0.0f;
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
    const std::size_t cellCount = hydrosphere.cellWaterDepthMeters.size();
    if (!hasHydrosphereOceanWindWaveFields(hydrosphere, cellCount) || cellIndex >= cellCount) {
        return;
    }
    const double clampedIceFraction = std::clamp(localIceFraction, 0.0, 1.0);
    decompositionInOut.seaIceConcentrationFraction = static_cast<float>(clampedIceFraction);
    if (clampedIceFraction > 1.0e-4 && hydrosphere.cellSeaIceThicknessMeters.size() == cellCount) {
        const double maximumFloatingThicknessMeters = std::max(0.0, decompositionInOut.effectiveWaterDepthMeters) /
                                                      simulation::columnHydrosphere::archimedesSeaIceDraftRatio;
        const double cellMeanThicknessMeters =
            std::max(0.0, static_cast<double>(hydrosphere.cellSeaIceThicknessMeters[cellIndex]));
        decompositionInOut.seaIceThicknessMeters = static_cast<float>(
            std::min(cellMeanThicknessMeters / std::max(clampedIceFraction, 0.05), maximumFloatingThicknessMeters));
    }
    if (hydrosphere.cellMarginalIcePenetrationMeters.size() == cellCount) {
        decompositionInOut.marginalIcePenetrationMeters =
            std::max(0.0f, hydrosphere.cellMarginalIcePenetrationMeters[cellIndex]);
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
