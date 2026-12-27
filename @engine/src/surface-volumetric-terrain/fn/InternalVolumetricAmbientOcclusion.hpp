#pragma once

#include "dual-contouring/schema/DualContouringGridSpecification.hpp"
#include "surface-volumetric-terrain/constant/VolumetricTerrainConstants.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>

namespace derivean::engine::surfaceVolumetricTerrain::detail {

[[nodiscard]] inline const std::array<glm::vec3, volumetricAmbientOcclusionRayCount>&
readFibonacciHemisphereRaysFloat() noexcept {
    static const std::array<glm::vec3, volumetricAmbientOcclusionRayCount> directions = [] {
        std::array<glm::vec3, volumetricAmbientOcclusionRayCount> table{};
        constexpr double goldenAngleRadians = 2.39996322972865332;
        for (std::size_t rayIndex = 0U; rayIndex < volumetricAmbientOcclusionRayCount; ++rayIndex) {
            const double normalizedIndex =
                (static_cast<double>(rayIndex) + 0.5) / static_cast<double>(volumetricAmbientOcclusionRayCount);
            const double elevationZ = 0.14 + 0.82 * normalizedIndex;
            const double planarRadius = std::sqrt(std::max(0.0, 1.0 - elevationZ * elevationZ));
            const double azimuthRadians = static_cast<double>(rayIndex) * goldenAngleRadians;
            table[rayIndex] =
                glm::vec3{static_cast<float>(planarRadius * std::cos(azimuthRadians)),
                          static_cast<float>(planarRadius * std::sin(azimuthRadians)), static_cast<float>(elevationZ)};
        }
        return table;
    }();
    return directions;
}

// Evaluates 12-ray Fibonacci hemisphere 3D volumetric ambient occlusion via O(1) float L1-cache trilinear lookups
// inside the already-sampled 18^3 signed-distance grid (zero extra SDF evaluations).
[[nodiscard]] inline float evaluateBakedVolumetricAmbientOcclusionFast(
    const float* cornerDistancesFloat, const dualContouring::DualContouringGridSpecification& specification,
    glm::vec3 positionChartMeters, glm::vec3 unitNormal) noexcept {
    const float voxelSpacingMeters = static_cast<float>(specification.cellSpacingMeters);
    const float inverseSpacing = 1.0f / voxelSpacingMeters;
    const float upperGridX = static_cast<float>(specification.cellCountX) - 1.0e-4f;
    const float upperGridY = static_cast<float>(specification.cellCountY) - 1.0e-4f;
    const float upperGridZ = static_cast<float>(specification.cellCountZ) - 1.0e-4f;
    const std::size_t strideY = static_cast<std::size_t>(specification.cellCountX) + 1U;
    const std::size_t strideZ = strideY * (static_cast<std::size_t>(specification.cellCountY) + 1U);
    const glm::vec3 baseGridPosition = (positionChartMeters - glm::vec3(specification.originMeters)) * inverseSpacing;

    const glm::vec3 helperAxis =
        std::abs(unitNormal.y) < 0.9f ? glm::vec3{0.0f, 1.0f, 0.0f} : glm::vec3{1.0f, 0.0f, 0.0f};
    const glm::vec3 tangentFirst = glm::normalize(glm::cross(helperAxis, unitNormal));
    const glm::vec3 tangentSecond = glm::cross(unitNormal, tangentFirst);
    constexpr std::array<float, 2U> probeStepMultipliers{0.75f, 2.25f};
    const float minimumClearance = 0.12f * voxelSpacingMeters;
    const float surfaceBias = 0.04f * voxelSpacingMeters;

    float visibilityAccumulator = 0.0f;
    const auto& localRays = readFibonacciHemisphereRaysFloat();
    for (const glm::vec3& localRay : localRays) {
        const glm::vec3 worldRay = localRay.x * tangentFirst + localRay.y * tangentSecond + localRay.z * unitNormal;
        float rayVisibility = 1.0f;
        for (const float stepMultiplier : probeStepMultipliers) {
            const float gridX = std::clamp(baseGridPosition.x + stepMultiplier * worldRay.x, 0.0f, upperGridX);
            const float gridY = std::clamp(baseGridPosition.y + stepMultiplier * worldRay.y, 0.0f, upperGridY);
            const float gridZ = std::clamp(baseGridPosition.z + stepMultiplier * worldRay.z, 0.0f, upperGridZ);
            const auto indexX0 = static_cast<std::uint32_t>(gridX);
            const auto indexY0 = static_cast<std::uint32_t>(gridY);
            const auto indexZ0 = static_cast<std::uint32_t>(gridZ);
            const float fractionX = gridX - static_cast<float>(indexX0);
            const float fractionY = gridY - static_cast<float>(indexY0);
            const float fractionZ = gridZ - static_cast<float>(indexZ0);
            const float* values = cornerDistancesFloat + static_cast<std::size_t>(indexZ0) * strideZ +
                                  static_cast<std::size_t>(indexY0) * strideY + static_cast<std::size_t>(indexX0);
            const float edge00 = values[0U] + fractionX * (values[1U] - values[0U]);
            const float edge10 = values[strideY] + fractionX * (values[strideY + 1U] - values[strideY]);
            const float edge01 = values[strideZ] + fractionX * (values[strideZ + 1U] - values[strideZ]);
            const float edge11 =
                values[strideZ + strideY] + fractionX * (values[strideZ + strideY + 1U] - values[strideZ + strideY]);
            const float lowerFace = edge00 + fractionY * (edge10 - edge00);
            const float upperFace = edge01 + fractionY * (edge11 - edge01);
            const float sampledDistanceMeters = lowerFace + fractionZ * (upperFace - lowerFace);
            const float expectedClearanceMeters =
                std::max(stepMultiplier * voxelSpacingMeters * localRay.z, minimumClearance);
            const float stepClearance =
                std::clamp((sampledDistanceMeters + surfaceBias) / expectedClearanceMeters, 0.0f, 1.0f);
            rayVisibility = std::min(rayVisibility, stepClearance);
        }
        visibilityAccumulator += rayVisibility;
    }
    return std::clamp(visibilityAccumulator / static_cast<float>(volumetricAmbientOcclusionRayCount), 0.08f, 1.0f);
}

} // namespace derivean::engine::surfaceVolumetricTerrain::detail
