#pragma once

#include "surface-relief/fn/ResolveHydrosphereWetBasin.hpp"
#include "surface-relief/fn/SphericalTangentFrame.hpp"
#include "surface-relief/schema/PlanetarySurfaceRelief.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>
#include <span>

namespace derivean::engine::planetView::detail {

struct SphericalTangentComponents {
    double east = 0.0;
    double north = 0.0;
};

[[nodiscard]] inline double sanitizeFiniteDouble(double value, double fallback = 0.0) noexcept {
    return std::isfinite(value) ? value : fallback;
}

template <typename Scalar>
[[nodiscard]] inline double interpolateBarycentricScalar(std::span<const Scalar> values,
                                                         const std::array<std::uint32_t, 3U>& vertexCellIndices,
                                                         const std::array<double, 3U>& barycentricWeights,
                                                         double fallback = 0.0) noexcept {
    if (values.empty()) {
        return fallback;
    }
    const std::size_t valueCount = values.size();
    if (vertexCellIndices[0U] >= valueCount || vertexCellIndices[1U] >= valueCount ||
        vertexCellIndices[2U] >= valueCount) {
        return fallback;
    }
    double sum = 0.0;
    for (std::size_t corner = 0U; corner < 3U; ++corner) {
        const double cornerValue = static_cast<double>(values[vertexCellIndices[corner]]);
        sum += barycentricWeights[corner] * (std::isfinite(cornerValue) ? cornerValue : fallback);
    }
    return sanitizeFiniteDouble(sum, fallback);
}

// Normalizes positive corner weights strictly over corners satisfying isCornerActive so submerged coastal quantities
// are never diluted by dry land vertices on mixed land/ocean triangles.
template <typename Predicate>
[[nodiscard]] inline bool computeNormalizedMaskedCornerWeights(const std::array<std::uint32_t, 3U>& vertexCellIndices,
                                                               const std::array<double, 3U>& candidateWeights,
                                                               Predicate&& isCornerActive,
                                                               std::array<double, 3U>& normalizedWeightsOut) noexcept {
    normalizedWeightsOut = {0.0, 0.0, 0.0};
    double weightSum = 0.0;
    for (std::size_t corner = 0U; corner < 3U; ++corner) {
        const double weight = std::max(0.0, candidateWeights[corner]);
        if (weight > 0.0 && isCornerActive(vertexCellIndices[corner])) {
            normalizedWeightsOut[corner] = weight;
            weightSum += weight;
        }
    }
    if (!(weightSum > 1.0e-12)) {
        return false;
    }
    const double inverseWeightSum = 1.0 / weightSum;
    for (double& weight : normalizedWeightsOut) {
        weight *= inverseWeightSum;
    }
    return true;
}

// Interpolates spherical (east, north) tangent vectors across a Delaunay triangle via 3D reconstruction and shortest-
// geodesic Levi-Civita parallel transport into the target tangent plane, avoiding opposite-sign cancellation at poles.
[[nodiscard]] inline SphericalTangentComponents interpolateSphericalTangentVector(
    std::span<const double> eastValues, std::span<const double> northValues,
    std::span<const core::Vector3Double> cellDirections, const std::array<std::uint32_t, 3U>& vertexCellIndices,
    const std::array<double, 3U>& cornerWeights, const glm::dvec3& targetDirectionUnit) noexcept {
    const std::size_t valueCount = std::min({eastValues.size(), northValues.size(), cellDirections.size()});
    if (valueCount == 0U || vertexCellIndices[0U] >= valueCount || vertexCellIndices[1U] >= valueCount ||
        vertexCellIndices[2U] >= valueCount) {
        return {};
    }
    const double targetLengthSquared = glm::dot(targetDirectionUnit, targetDirectionUnit);
    if (!(targetLengthSquared > 1.0e-12)) {
        return {};
    }
    const glm::dvec3 targetNormal = targetDirectionUnit / std::sqrt(targetLengthSquared);
    glm::dvec3 targetEast{};
    glm::dvec3 targetNorth{};
    surfaceExplorer::detail::computeSphericalEastNorthAxes(targetNormal, targetEast, targetNorth);

    glm::dvec3 transportedSum{0.0, 0.0, 0.0};
    for (std::size_t corner = 0U; corner < 3U; ++corner) {
        const double weight = cornerWeights[corner];
        if (!(weight > 0.0)) {
            continue;
        }
        const std::uint32_t cellIndex = vertexCellIndices[corner];
        const double cornerEastValue = sanitizeFiniteDouble(eastValues[cellIndex]);
        const double cornerNorthValue = sanitizeFiniteDouble(northValues[cellIndex]);
        const auto& direction = cellDirections[cellIndex];
        const glm::dvec3 rawCornerNormal{direction.coordinateX, direction.coordinateY, direction.coordinateZ};
        const double cornerLengthSquared = glm::dot(rawCornerNormal, rawCornerNormal);
        if (!(cornerLengthSquared > 1.0e-12)) {
            continue;
        }
        const glm::dvec3 cornerNormal = rawCornerNormal / std::sqrt(cornerLengthSquared);
        glm::dvec3 cornerEast{};
        glm::dvec3 cornerNorth{};
        surfaceExplorer::detail::computeSphericalEastNorthAxes(cornerNormal, cornerEast, cornerNorth);
        const glm::dvec3 sourceVector = cornerEastValue * cornerEast + cornerNorthValue * cornerNorth;
        transportedSum +=
            weight * surfaceExplorer::detail::parallelTransportTangentVector(cornerNormal, targetNormal, sourceVector);
    }
    return SphericalTangentComponents{
        .east = sanitizeFiniteDouble(glm::dot(transportedSum, targetEast)),
        .north = sanitizeFiniteDouble(glm::dot(transportedSum, targetNorth)),
    };
}

struct SubmergedOceanAttributionSample {
    double significantWaveHeightMeters = 0.0;
    SphericalTangentComponents oceanVelocity{};
    double ekmanUpwellingVelocityMetersPerSecond = 0.0;
    double oceanHeatConvergenceWattsPerSquareMeter = 0.0;
};

[[nodiscard]] inline SubmergedOceanAttributionSample sampleSubmergedOceanAttribution(
    const surfaceExplorer::PlanetarySurfaceRelief& relief,
    const surfaceExplorer::detail::ResolvedHydrosphereWetBasin& wetBasin,
    std::span<const core::Vector3Double> cellDirections, const std::array<std::uint32_t, 3U>& vertexCellIndices,
    const glm::dvec3& targetDirectionUnit, double waterDepthMeters) noexcept {
    SubmergedOceanAttributionSample sample{};
    if (!(waterDepthMeters > 0.0) || !wetBasin.valid) {
        return sample;
    }
    std::array<double, 3U> wetCornerWeights{};
    if (computeNormalizedMaskedCornerWeights(
            vertexCellIndices, wetBasin.activeBasinWeights,
            [&](std::uint32_t cellIndex) noexcept {
                return relief.hydrosphere.cellWaterDepthMeters[cellIndex] > 0.0f;
            },
            wetCornerWeights)) {
        sample.significantWaveHeightMeters = interpolateBarycentricScalar(
            std::span<const float>(relief.hydrosphere.cellOceanSignificantWaveHeightMeters), vertexCellIndices,
            wetCornerWeights, 0.0);
    }
    const auto& oceanCirculation = relief.processFields.oceanCirculation;
    if (oceanCirculation && oceanCirculation->hasActiveOceanCirculation) {
        const bool hasOceanMask = oceanCirculation->activeOceanMask.size() == cellDirections.size();
        std::array<double, 3U> oceanCornerWeights{};
        if (computeNormalizedMaskedCornerWeights(
                vertexCellIndices, wetBasin.activeBasinWeights,
                [&](std::uint32_t cellIndex) noexcept {
                    return hasOceanMask ? (oceanCirculation->activeOceanMask[cellIndex] != 0U)
                                        : (relief.hydrosphere.cellWaterDepthMeters[cellIndex] > 0.0f);
                },
                oceanCornerWeights)) {
            sample.oceanVelocity = interpolateSphericalTangentVector(
                oceanCirculation->oceanVelocityEastMetersPerSecond, oceanCirculation->oceanVelocityNorthMetersPerSecond,
                cellDirections, vertexCellIndices, oceanCornerWeights, targetDirectionUnit);
            sample.ekmanUpwellingVelocityMetersPerSecond = interpolateBarycentricScalar(
                std::span<const double>(oceanCirculation->ekmanUpwellingVelocityMetersPerSecond), vertexCellIndices,
                oceanCornerWeights, 0.0);
            sample.oceanHeatConvergenceWattsPerSquareMeter = interpolateBarycentricScalar(
                std::span<const double>(oceanCirculation->oceanHeatConvergenceWattsPerSquareMeter), vertexCellIndices,
                oceanCornerWeights, 0.0);
        }
    }
    return sample;
}

} // namespace derivean::engine::planetView::detail
