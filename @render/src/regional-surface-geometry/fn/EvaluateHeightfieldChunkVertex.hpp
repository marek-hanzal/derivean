#pragma once

#include "regional-surface-geometry/constant/RegionalSurfaceGeometry.hpp"
#include "surface-chunk-stream/constant/SurfaceChunkResolution.hpp"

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

// Mirrors SurfaceHeightfieldVertex.slang evaluateHeightfieldElevation for a grid corner in [-1, 17]^2.
[[nodiscard]] inline float evaluateBakedHeightfieldElevationMeters(std::span<const glm::vec4> words,
                                                                   glm::ivec2 corner) noexcept {
    const std::size_t paddedIndex = static_cast<std::size_t>(corner.y + 1) * heightfieldPaddedVerticesPerSide +
                                    static_cast<std::size_t>(corner.x + 1);
    constexpr std::size_t primaryElevationBase = 2U;
    return loadBakedHeightfieldScalar(words, primaryElevationBase, paddedIndex);
}

// Mirrors SurfaceHeightfieldVertex.slang evaluateHeightfieldCornerNormal using the 19x19 ghost border.
[[nodiscard]] inline glm::vec3 evaluateBakedHeightfieldCornerNormal(std::span<const glm::vec4> words, glm::ivec2 corner,
                                                                    float radiusMeters) noexcept {
    const glm::vec4 chunk = words[0U];
    const float spacingMeters = chunk.z / static_cast<float>(engine::surfaceExplorer::cellsPerSurfaceChunkSide);
    const float leftElevation = evaluateBakedHeightfieldElevationMeters(words, {corner.x - 1, corner.y});
    const float rightElevation = evaluateBakedHeightfieldElevationMeters(words, {corner.x + 1, corner.y});
    const float northElevation = evaluateBakedHeightfieldElevationMeters(words, {corner.x, corner.y - 1});
    const float southElevation = evaluateBakedHeightfieldElevationMeters(words, {corner.x, corner.y + 1});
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
