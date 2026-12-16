#pragma once

#include "regional-surface-geometry/constant/RegionalSurfaceGeometry.hpp"
#include "surface-chunk-stream/constant/SurfaceChunkResolution.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <glm/geometric.hpp>
#include <glm/vec2.hpp>
#include <glm/vec3.hpp>
#include <glm/vec4.hpp>
#include <span>

namespace derivean::render::world {

[[nodiscard]] inline float loadBakedHeightfieldScalar(std::span<const glm::vec4> words, std::size_t baseWordIndex,
                                                      std::size_t scalarIndex) noexcept {
    return words[baseWordIndex + scalarIndex / 4U][static_cast<glm::length_t>(scalarIndex % 4U)];
}

[[nodiscard]] inline glm::vec3 projectHeightfieldChartPoint(glm::vec2 chartMeters, float radiusMeters) noexcept {
    const glm::vec2 scaled = chartMeters / radiusMeters;
    const float squaredOffset = glm::dot(scaled, scaled);
    const float length = std::sqrt(1.0f + squaredOffset);
    return {chartMeters.x / length, -radiusMeters * squaredOffset / (length * (1.0f + length)), chartMeters.y / length};
}

[[nodiscard]] inline float evaluateHeightfieldCascadeBlendWeight(glm::vec2 chartMeters, glm::vec3 cameraSurfacePoint,
                                                                 float radiusMeters,
                                                                 glm::vec4 blendParameters) noexcept {
    if (blendParameters.z < 0.5f || blendParameters.y <= blendParameters.x) {
        return 0.0f;
    }
    const glm::vec3 sampleSurfacePoint = projectHeightfieldChartPoint(chartMeters, radiusMeters);
    const float planetDistanceMeters = glm::length(sampleSurfacePoint - cameraSurfacePoint);
    const float fraction =
        std::clamp((planetDistanceMeters - blendParameters.x) / (blendParameters.y - blendParameters.x), 0.0f, 1.0f);
    return fraction * fraction * (3.0f - 2.0f * fraction);
}

// Mirrors SurfaceHeightfieldVertex.slang evaluateHeightfieldBlendedElevation for a grid corner in [-1, 17]^2.
[[nodiscard]] inline float evaluateBakedHeightfieldElevationMeters(std::span<const glm::vec4> words, glm::ivec2 corner,
                                                                   glm::vec3 cameraSurfacePoint,
                                                                   float radiusMeters) noexcept {
    const glm::vec4 chunk = words[0U];
    const glm::vec4 blendParameters = words[1U];
    const float spacingMeters = chunk.z / static_cast<float>(engine::surfaceExplorer::cellsPerSurfaceChunkSide);
    const std::size_t paddedIndex = static_cast<std::size_t>(corner.y + 1) * heightfieldPaddedVerticesPerSide +
                                    static_cast<std::size_t>(corner.x + 1);
    constexpr std::size_t primaryElevationBase = 2U;
    constexpr std::size_t secondaryElevationBase = 2U + heightfieldStageWords;
    const float primaryElevation = loadBakedHeightfieldScalar(words, primaryElevationBase, paddedIndex);
    if (blendParameters.z < 0.5f) {
        return primaryElevation;
    }
    const glm::vec2 chartMeters = glm::vec2{chunk.x, chunk.y} + glm::vec2{corner} * spacingMeters;
    const float blendWeight =
        evaluateHeightfieldCascadeBlendWeight(chartMeters, cameraSurfacePoint, radiusMeters, blendParameters);
    if (blendWeight <= 0.0f) {
        return primaryElevation;
    }
    const float secondaryElevation = loadBakedHeightfieldScalar(words, secondaryElevationBase, paddedIndex);
    return primaryElevation + blendWeight * (secondaryElevation - primaryElevation);
}

// Mirrors SurfaceHeightfieldVertex.slang evaluateHeightfieldBlendedCornerNormal using the 19x19 ghost border.
[[nodiscard]] inline glm::vec3 evaluateBakedHeightfieldCornerNormal(std::span<const glm::vec4> words, glm::ivec2 corner,
                                                                    glm::vec3 cameraSurfacePoint,
                                                                    float radiusMeters) noexcept {
    const glm::vec4 chunk = words[0U];
    const float spacingMeters = chunk.z / static_cast<float>(engine::surfaceExplorer::cellsPerSurfaceChunkSide);
    const float leftElevation =
        evaluateBakedHeightfieldElevationMeters(words, {corner.x - 1, corner.y}, cameraSurfacePoint, radiusMeters);
    const float rightElevation =
        evaluateBakedHeightfieldElevationMeters(words, {corner.x + 1, corner.y}, cameraSurfacePoint, radiusMeters);
    const float northElevation =
        evaluateBakedHeightfieldElevationMeters(words, {corner.x, corner.y - 1}, cameraSurfacePoint, radiusMeters);
    const float southElevation =
        evaluateBakedHeightfieldElevationMeters(words, {corner.x, corner.y + 1}, cameraSurfacePoint, radiusMeters);
    const float inverseTwoSpacing = 1.0f / (2.0f * spacingMeters);
    const float slopeEast = (rightElevation - leftElevation) * inverseTwoSpacing;
    const float slopeSouth = (southElevation - northElevation) * inverseTwoSpacing;
    const glm::vec2 chartMeters = glm::vec2{chunk.x, chunk.y} + glm::vec2{corner} * spacingMeters;
    const glm::vec3 outward =
        glm::normalize(glm::vec3{chartMeters.x / radiusMeters, 1.0f, chartMeters.y / radiusMeters});
    const glm::vec3 eastTangent = glm::normalize(glm::vec3{1.0f, 0.0f, 0.0f} - outward * outward.x);
    const glm::vec3 southTangent = glm::normalize(glm::cross(eastTangent, outward));
    return glm::normalize(outward - slopeEast * eastTangent - slopeSouth * southTangent);
}

} // namespace derivean::render::world
