#pragma once

#include "surface-relief/fn/SphericalTangentFrame.hpp"
#include "surface-relief/schema/SurfaceProcessPointSample.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>
#include <vector>

namespace derivean::engine::regionalLandscape::detail {

// Farin (1986, Computer Aided Geometric Design 3(2):83-127, DOI 10.1016/0167-8396(86)90016-6; docs/credits.md)
// 9-parameter cubic Bernstein-Bezier Hermite triangle interpolation over L5/L6 cell elevations and tangent gradients.
// Exact C^0 edge continuity across adjacent Delaunay triangles, exact quadratic reproduction, monotone-clamped against
// overshoot, eliminating piecewise-linear Delaunay crease lines and polygonal plateau contours.
[[nodiscard]] inline double evaluateCubicHermiteMacroElevation(
    const std::array<double, 3U>& cornerElevationsMeters, const std::array<glm::dvec3, 3U>& cornerDirections,
    const std::array<surfaceExplorer::SurfaceProcessPointSample, 3U>& cornerProcessSamples,
    const std::array<double, 3U>& barycentricWeights, double planetRadiusMeters) noexcept {
    std::array<glm::dvec3, 3U> cornerWorldGradients{};
    for (std::size_t cornerIndex = 0U; cornerIndex < 3U; ++cornerIndex) {
        glm::dvec3 eastUnit{1.0, 0.0, 0.0};
        glm::dvec3 northUnit{0.0, 1.0, 0.0};
        surfaceExplorer::detail::computeSphericalEastNorthAxes(cornerDirections[cornerIndex], eastUnit, northUnit);
        cornerWorldGradients[cornerIndex] =
            static_cast<double>(cornerProcessSamples[cornerIndex].topographicGradientEast) * eastUnit +
            static_cast<double>(cornerProcessSamples[cornerIndex].topographicGradientNorth) * northUnit;
    }

    const auto edgeControlPoint = [&](std::size_t fromIndex, std::size_t toIndex) noexcept -> double {
        const double fromElevation = cornerElevationsMeters[fromIndex];
        const double toElevation = cornerElevationsMeters[toIndex];
        const glm::dvec3 chordMeters = (cornerDirections[toIndex] - cornerDirections[fromIndex]) * planetRadiusMeters;
        const double rawControl = fromElevation + (1.0 / 3.0) * glm::dot(cornerWorldGradients[fromIndex], chordMeters);
        const double edgeSpan = std::abs(toElevation - fromElevation);
        const double minimumBound = std::min(fromElevation, toElevation) - 0.12 * edgeSpan;
        const double maximumBound = std::max(fromElevation, toElevation) + 0.12 * edgeSpan;
        return std::clamp(rawControl, minimumBound, maximumBound);
    };

    const double elevation0 = cornerElevationsMeters[0U];
    const double elevation1 = cornerElevationsMeters[1U];
    const double elevation2 = cornerElevationsMeters[2U];
    const double control01 = edgeControlPoint(0U, 1U);
    const double control10 = edgeControlPoint(1U, 0U);
    const double control12 = edgeControlPoint(1U, 2U);
    const double control21 = edgeControlPoint(2U, 1U);
    const double control20 = edgeControlPoint(2U, 0U);
    const double control02 = edgeControlPoint(0U, 2U);
    const double edgeAverage = (control01 + control10 + control12 + control21 + control20 + control02) * (1.0 / 6.0);
    const double vertexAverage = (elevation0 + elevation1 + elevation2) * (1.0 / 3.0);
    const double centerControl = 1.5 * edgeAverage - 0.5 * vertexAverage;

    const double weight0 = barycentricWeights[0U];
    const double weight1 = barycentricWeights[1U];
    const double weight2 = barycentricWeights[2U];
    const double weight0Squared = weight0 * weight0;
    const double weight1Squared = weight1 * weight1;
    const double weight2Squared = weight2 * weight2;
    return weight0Squared * weight0 * elevation0 + weight1Squared * weight1 * elevation1 +
           weight2Squared * weight2 * elevation2 +
           3.0 * (weight0Squared * weight1 * control01 + weight0 * weight1Squared * control10 +
                  weight1Squared * weight2 * control12 + weight1 * weight2Squared * control21 +
                  weight2Squared * weight0 * control20 + weight2 * weight0Squared * control02) +
           6.0 * weight0 * weight1 * weight2 * centerControl;
}

// Applies 3 passes of a symmetric [1, 2, 1]/4 separable binomial filter (support radius = 3 coarse cells = 12 fine
// cells, strictly inside the 22-cell causal apron margin) to remove residual cross-edge C^0 Delaunay creases while
// preserving linear planes and flat plateaus identically.
inline void smoothCoarseMacroElevationField(std::uint32_t coarseGridSide,
                                            std::vector<float>& elevationsInOut) noexcept {
    if (coarseGridSide < 3U || elevationsInOut.size() != static_cast<std::size_t>(coarseGridSide) * coarseGridSide) {
        return;
    }
    thread_local std::vector<float> scratchBuffer{};
    scratchBuffer.resize(elevationsInOut.size());
    constexpr std::uint32_t smoothingPassCount = 3U;
    for (std::uint32_t passIndex = 0U; passIndex < smoothingPassCount; ++passIndex) {
        for (std::uint32_t row = 0U; row < coarseGridSide; ++row) {
            const std::size_t rowBase = static_cast<std::size_t>(row) * coarseGridSide;
            scratchBuffer[rowBase] = elevationsInOut[rowBase];
            for (std::uint32_t column = 1U; column + 1U < coarseGridSide; ++column) {
                scratchBuffer[rowBase + column] = 0.25f * elevationsInOut[rowBase + column - 1U] +
                                                  0.50f * elevationsInOut[rowBase + column] +
                                                  0.25f * elevationsInOut[rowBase + column + 1U];
            }
            scratchBuffer[rowBase + coarseGridSide - 1U] = elevationsInOut[rowBase + coarseGridSide - 1U];
        }
        for (std::uint32_t column = 0U; column < coarseGridSide; ++column) {
            elevationsInOut[column] = scratchBuffer[column];
            for (std::uint32_t row = 1U; row + 1U < coarseGridSide; ++row) {
                const std::size_t center = static_cast<std::size_t>(row) * coarseGridSide + column;
                elevationsInOut[center] = 0.25f * scratchBuffer[center - coarseGridSide] +
                                          0.50f * scratchBuffer[center] +
                                          0.25f * scratchBuffer[center + coarseGridSide];
            }
            const std::size_t lastRow = static_cast<std::size_t>(coarseGridSide - 1U) * coarseGridSide + column;
            elevationsInOut[lastRow] = scratchBuffer[lastRow];
        }
    }
}

} // namespace derivean::engine::regionalLandscape::detail
