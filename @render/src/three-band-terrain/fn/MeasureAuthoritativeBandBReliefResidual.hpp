#pragma once

#include "breakline-meshlets/schema/BreaklineAlignedMeshlet.hpp"
#include "three-band-terrain/fn/BandBSampledNodeRecord.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>
#include <limits>
#include <span>

namespace derivean::render::world::detail {

// Measures the actual authoritative sub-tile differential erosion amplitude (from #573 mesoscale incision) and the
// exact perpendicular QEM simplification residual discarded on steep bare-bedrock wall triangles (0.0 m on any
// un-incised planar slope, preventing invented shader-only depth cavities).
[[nodiscard]] inline AuthoritativeBandBReliefResidual measureAuthoritativeBandBReliefResidual(
    std::span<const double> surfaceElevationsMeters, std::span<const BandBSampledNodeRecord> sampledNodes,
    std::uint32_t gridSide, double originEastMeters, double originSouthMeters, double nodeSpacingMeters,
    const engine::breaklineMeshlets::BreaklineAlignedMeshlet& compiledMeshlet) noexcept {
    AuthoritativeBandBReliefResidual residual{};
    if (gridSide < 2U || !(nodeSpacingMeters > 0.0) || sampledNodes.size() != surfaceElevationsMeters.size()) {
        return residual;
    }

    double minimumMesoscaleDeltaMeters = std::numeric_limits<double>::infinity();
    double maximumMesoscaleDeltaMeters = -std::numeric_limits<double>::infinity();
    std::size_t activeMesoscaleBedrockNodes = 0U;
    for (const BandBSampledNodeRecord& node : sampledNodes) {
        const float exposedWeight =
            std::clamp(node.bareBedrockExposure * (1.0f - node.overburdenCoverFraction), 0.0f, 1.0f);
        if (node.mesoscaleApplied && exposedWeight >= 0.25f) {
            minimumMesoscaleDeltaMeters = std::min(minimumMesoscaleDeltaMeters, node.mesoscaleElevationDeltaMeters);
            maximumMesoscaleDeltaMeters = std::max(maximumMesoscaleDeltaMeters, node.mesoscaleElevationDeltaMeters);
            ++activeMesoscaleBedrockNodes;
        }
    }
    if (activeMesoscaleBedrockNodes >= 2U) {
        const double differentialSpanMeters = maximumMesoscaleDeltaMeters - minimumMesoscaleDeltaMeters;
        if (differentialSpanMeters > 1.0e-3) {
            residual.mesoscaleDifferentialErosionMeters = differentialSpanMeters;
        }
    }

    const double steepWallCosineCeiling = 1.0 / std::sqrt(1.0 + 0.48 * 0.48);
    const double inverseSpacing = 1.0 / nodeSpacingMeters;
    const auto maximumGridIndex = static_cast<std::int32_t>(gridSide - 1U);
    double maximumPerpendicularResidualMeters = 0.0;
    const std::size_t indexCount = compiledMeshlet.triangleIndices.size();
    for (std::size_t offset = 0U; offset + 2U < indexCount; offset += 3U) {
        const glm::dvec3 vertexZero(compiledMeshlet.vertices[compiledMeshlet.triangleIndices[offset]].positionMeters);
        const glm::dvec3 vertexOne(
            compiledMeshlet.vertices[compiledMeshlet.triangleIndices[offset + 1U]].positionMeters);
        const glm::dvec3 vertexTwo(
            compiledMeshlet.vertices[compiledMeshlet.triangleIndices[offset + 2U]].positionMeters);
        const glm::dvec3 faceAreaNormal = glm::cross(vertexOne - vertexZero, vertexTwo - vertexZero);
        const double areaNormalLength = glm::length(faceAreaNormal);
        if (areaNormalLength <= 1.0e-12) {
            continue;
        }
        const double normalUpMagnitude = std::abs(faceAreaNormal.y) / areaNormalLength;
        if (normalUpMagnitude > steepWallCosineCeiling) {
            continue;
        }
        const double determinant = (vertexOne.x - vertexZero.x) * (vertexTwo.z - vertexZero.z) -
                                   (vertexTwo.x - vertexZero.x) * (vertexOne.z - vertexZero.z);
        if (std::abs(determinant) <= 1.0e-9) {
            continue;
        }
        const double inverseDeterminant = 1.0 / determinant;
        const double minimumEast = std::min({vertexZero.x, vertexOne.x, vertexTwo.x});
        const double maximumEast = std::max({vertexZero.x, vertexOne.x, vertexTwo.x});
        const double minimumSouth = std::min({vertexZero.z, vertexOne.z, vertexTwo.z});
        const double maximumSouth = std::max({vertexZero.z, vertexOne.z, vertexTwo.z});
        const std::int32_t firstEast =
            std::clamp(static_cast<std::int32_t>(std::floor((minimumEast - originEastMeters) * inverseSpacing)), 0,
                       maximumGridIndex);
        const std::int32_t lastEast =
            std::clamp(static_cast<std::int32_t>(std::ceil((maximumEast - originEastMeters) * inverseSpacing)), 0,
                       maximumGridIndex);
        const std::int32_t firstSouth =
            std::clamp(static_cast<std::int32_t>(std::floor((minimumSouth - originSouthMeters) * inverseSpacing)), 0,
                       maximumGridIndex);
        const std::int32_t lastSouth =
            std::clamp(static_cast<std::int32_t>(std::ceil((maximumSouth - originSouthMeters) * inverseSpacing)), 0,
                       maximumGridIndex);

        for (std::int32_t southIndex = firstSouth; southIndex <= lastSouth; ++southIndex) {
            const double southMeters = originSouthMeters + static_cast<double>(southIndex) * nodeSpacingMeters;
            for (std::int32_t eastIndex = firstEast; eastIndex <= lastEast; ++eastIndex) {
                const std::size_t slot =
                    static_cast<std::size_t>(southIndex) * gridSide + static_cast<std::size_t>(eastIndex);
                const BandBSampledNodeRecord& node = sampledNodes[slot];
                const float exposedWeight =
                    std::clamp(node.bareBedrockExposure * (1.0f - node.overburdenCoverFraction), 0.0f, 1.0f);
                if (exposedWeight < 0.25f) {
                    continue;
                }
                const double eastMeters = originEastMeters + static_cast<double>(eastIndex) * nodeSpacingMeters;
                const double deltaEast = eastMeters - vertexZero.x;
                const double deltaSouth = southMeters - vertexZero.z;
                const double weightOne =
                    (deltaEast * (vertexTwo.z - vertexZero.z) - (vertexTwo.x - vertexZero.x) * deltaSouth) *
                    inverseDeterminant;
                const double weightTwo =
                    ((vertexOne.x - vertexZero.x) * deltaSouth - deltaEast * (vertexOne.z - vertexZero.z)) *
                    inverseDeterminant;
                const double weightZero = 1.0 - weightOne - weightTwo;
                if (weightZero >= -1.0e-6 && weightOne >= -1.0e-6 && weightTwo >= -1.0e-6) {
                    const double triangleElevationMeters =
                        weightZero * vertexZero.y + weightOne * vertexOne.y + weightTwo * vertexTwo.y;
                    const double perpendicularResidualMeters =
                        std::abs(surfaceElevationsMeters[slot] - triangleElevationMeters) * normalUpMagnitude;
                    maximumPerpendicularResidualMeters =
                        std::max(maximumPerpendicularResidualMeters, perpendicularResidualMeters);
                }
            }
        }
    }
    if (maximumPerpendicularResidualMeters > 1.0e-3) {
        residual.steepWallSimplificationResidualMeters = maximumPerpendicularResidualMeters;
    }
    return residual;
}

} // namespace derivean::render::world::detail
