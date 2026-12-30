#pragma once

#include <glm/vec4.hpp>

namespace derivean::render::sdfGlobalIllumination {

// Matches Slang SdfGlobalIlluminationUniforms (96 bytes, 6 x 16B std140).
struct alignas(16) SdfGlobalIlluminationUniforms {
    // x: halfWidthPixels, y: halfHeightPixels, z: frameSequenceIndex, w: flags.
    glm::uvec4 halfDimensionsAndFlags{0U, 0U, 0U, 0U};
    // x: minimumActiveHalfX, y: minimumActiveHalfY, z: maximumActiveHalfX (inclusive), w: maximumActiveHalfY.
    glm::uvec4 activeHalfViewportBounds{0U, 0U, 0U, 0U};
    // x: inverseHalfWidth, y: inverseHalfHeight, z: accumulatedHistoryFrameCount, w: bandAMaximumDistanceMeters.
    glm::vec4 inverseHalfSizeAndParameters{0.0f, 0.0f, 0.0f, 142.0f};
    // x: maximumConeReachMeters, y: coneTangentHalfAperture, z: temporalMinimumBlendWeight, w: reserved.
    glm::vec4 coneTracingParameters{26.0f, 0.55f, 0.12f, 0.0f};
    // xy: motion-vector full-target UV to half-resolution UV scale, zw: inverse full-target width and height.
    glm::vec4 motionVectorScaleAndInverseTargetSize{1.0f, 1.0f, 0.0f, 0.0f};
    // Row 3 of previousUnjitteredViewProjectionInCurrentChart: dot(xyz, eyeRelativeChartMeters) + w equals
    // expected previous-frame opaque linear depth in meters (chart re-anchor invariant).
    glm::vec4 previousClipDepthRow{0.0f, 0.0f, -1.0f, 0.0f};
};

static_assert(sizeof(SdfGlobalIlluminationUniforms) == 96U);

} // namespace derivean::render::sdfGlobalIllumination
