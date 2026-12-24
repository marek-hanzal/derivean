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

// Mirrors SurfaceHeightfieldVertex.slang evaluateHeightfieldElevation for a grid corner in [-1, 17]^2.
[[nodiscard]] inline float evaluateBakedHeightfieldElevationMeters(std::span<const glm::vec4> words,
                                                                   glm::ivec2 corner) noexcept {
    const std::size_t paddedIndex = static_cast<std::size_t>(corner.y + 1) * heightfieldPaddedVerticesPerSide +
                                    static_cast<std::size_t>(corner.x + 1);
    constexpr std::size_t primaryElevationBase = 2U;
    return loadBakedHeightfieldScalar(words, primaryElevationBase, paddedIndex);
}

// Mirrors SurfaceRoofTopology.slang evaluateEdgePreservingAxisSlope (van Leer 1974 harmonic limiter; docs/credits.md).
[[nodiscard]] inline float evaluateEdgePreservingAxisSlope(float backwardElevation, float centerElevation,
                                                           float forwardElevation, float inverseSpacing) noexcept {
    const float slopeBackward = (centerElevation - backwardElevation) * inverseSpacing;
    const float slopeForward = (forwardElevation - centerElevation) * inverseSpacing;
    const float slopeCentral = 0.5f * (slopeBackward + slopeForward);
    const float inverseBackwardLength = 1.0f / std::sqrt(1.0f + slopeBackward * slopeBackward);
    const float inverseForwardLength = 1.0f / std::sqrt(1.0f + slopeForward * slopeForward);
    const float cosineKink = (inverseBackwardLength * inverseForwardLength) +
                             (slopeBackward * inverseBackwardLength) * (slopeForward * inverseForwardLength);
    const float angularKink = std::clamp(1.0f - cosineKink, 0.0f, 1.0f);
    const float normalizedKink = std::clamp((angularKink - 0.035f) / (0.20f - 0.035f), 0.0f, 1.0f);
    const float kinkWeight = normalizedKink * normalizedKink * (3.0f - 2.0f * normalizedKink);
    const float slopeProduct = slopeBackward * slopeForward;
    const float slopeSum = slopeBackward + slopeForward;
    const float slopeHarmonic =
        (slopeProduct > 0.0f && std::abs(slopeSum) > 1.0e-6f) ? ((2.0f * slopeProduct) / slopeSum) : 0.0f;
    return slopeCentral + (0.55f * kinkWeight) * (slopeHarmonic - slopeCentral);
}

// Mirrors SurfaceHeightfieldVertex.slang evaluateHeightfieldCornerNormal using the 5-point cardinal stencil.
[[nodiscard]] inline glm::vec3 evaluateBakedHeightfieldCornerNormal(std::span<const glm::vec4> words, glm::ivec2 corner,
                                                                    float radiusMeters) noexcept {
    const glm::vec4 chunk = words[0U];
    const float spacingMeters = chunk.z / static_cast<float>(engine::surfaceExplorer::cellsPerSurfaceChunkSide);
    const float leftElevation = evaluateBakedHeightfieldElevationMeters(words, {corner.x - 1, corner.y});
    const float centerElevation = evaluateBakedHeightfieldElevationMeters(words, corner);
    const float rightElevation = evaluateBakedHeightfieldElevationMeters(words, {corner.x + 1, corner.y});
    const float northElevation = evaluateBakedHeightfieldElevationMeters(words, {corner.x, corner.y - 1});
    const float southElevation = evaluateBakedHeightfieldElevationMeters(words, {corner.x, corner.y + 1});
    const float inverseSpacing = 1.0f / spacingMeters;
    const float slopeEast =
        evaluateEdgePreservingAxisSlope(leftElevation, centerElevation, rightElevation, inverseSpacing);
    const float slopeSouth =
        evaluateEdgePreservingAxisSlope(northElevation, centerElevation, southElevation, inverseSpacing);
    const glm::vec2 chartMeters = glm::vec2{chunk.x, chunk.y} + glm::vec2{corner} * spacingMeters;
    const glm::vec3 outward =
        glm::normalize(glm::vec3{chartMeters.x / radiusMeters, 1.0f, chartMeters.y / radiusMeters});
    const glm::vec3 eastTangent = glm::normalize(glm::vec3{1.0f, 0.0f, 0.0f} - outward * outward.x);
    const glm::vec3 southTangent = glm::normalize(glm::cross(eastTangent, outward));
    return glm::normalize(outward - slopeEast * eastTangent - slopeSouth * southTangent);
}

} // namespace derivean::render::world
