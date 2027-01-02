#pragma once

#include <cstdint>
#include <glm/vec4.hpp>

namespace derivean::render::auroraAirglow {

// Matches AuroraAirglowPassUniforms in AuroraAirglowUniforms.slang byte-for-byte (192 bytes, 16-byte aligned).
struct alignas(16) AuroraAirglowPassUniforms {
    // xyz: current world camera forward basis, w: elapsed display time in seconds for slow curtain/ray undulation.
    glm::vec4 worldLookAndElapsedSeconds{0.0f, 0.0f, -1.0f, 0.0f};
    // xyz: current scaled world camera right basis, w: atmospheric scale height in meters.
    glm::vec4 worldRightAndScaleHeightMeters{1.0f, 0.0f, 0.0f, 8400.0f};
    // xyz: current scaled world camera up basis, w: upper-atmosphere emission eligibility scale in [0, 1].
    glm::vec4 worldUpAndEmissionScale{0.0f, 1.0f, 0.0f, 0.0f};
    // xyz: observer planetary-centered world position in meters, w: solid planet radius in meters.
    glm::vec4 observerPositionAndPlanetRadiusMeters{0.0f, 6'371'000.0f, 0.0f, 6'371'000.0f};
    // xyz: world-space unit vector toward the host star, w: solid planet occluder radius in meters.
    glm::vec4 sunDirectionAndOccluderRadiusMeters{0.0f, -1.0f, 0.0f, 6'371'000.0f};
    // xyz: previous frame world camera forward basis, w: effective cloud deck coverage in [0, 1].
    glm::vec4 previousWorldLookAndCloudCoverage{0.0f, 0.0f, -1.0f, 0.0f};
    // xyz: previous frame scaled world camera right basis, w: vertical surface direct sun transmittance in [0, 1].
    glm::vec4 previousWorldRightAndVerticalTransmittance{1.0f, 0.0f, 0.0f, 1.0f};
    // xyz: previous frame scaled world camera up basis, w: temporal history valid flag (1.0 valid, 0.0 reset).
    glm::vec4 previousWorldUpAndHistoryValid{0.0f, 1.0f, 0.0f, 0.0f};
    // Local tangent chart-to-world orthonormal basis (East, Up, South) for hemisphere reflections and directional GI.
    glm::vec4 chartEastWorldAndReserved{1.0f, 0.0f, 0.0f, 0.0f};
    glm::vec4 chartUpWorldAndReserved{0.0f, 1.0f, 0.0f, 0.0f};
    glm::vec4 chartSouthWorldAndReserved{0.0f, 0.0f, 1.0f, 0.0f};
    // x: half-res layer width, y: half-res layer height, z: hemisphere map dimension, w: temporal frame index.
    glm::uvec4 dimensionsAndFrameIndex{0U, 0U, 128U, 0U};
};

static_assert(sizeof(AuroraAirglowPassUniforms) == 192U);
static_assert(alignof(AuroraAirglowPassUniforms) == 16U);

} // namespace derivean::render::auroraAirglow
