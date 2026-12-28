#pragma once

#include <cstddef>
#include <glm/vec4.hpp>

namespace derivean::engine::breaklineMeshlets {

// 16-byte aligned 3D structural cleavage and bedding orientation frame packed for GPU Band B shell raymarching and
// matched by Band A analytical multi-plane QEF contouring.
struct alignas(16) JointCleavageFrame {
    // xyz: primary fracture plane unit normal in chart coordinates (east, elevation, south), w: spacing in meters.
    glm::vec4 primaryJointNormalAndSpacingMeters{1.0f, 0.0f, 0.0f, 2.0f};
    // xyz: secondary fracture plane unit normal in chart coordinates, w: spacing in meters.
    glm::vec4 secondaryJointNormalAndSpacingMeters{0.0f, 0.0f, 1.0f, 3.0f};
    // xyz: bedding plane unit normal in chart coordinates, w: parting spacing in meters.
    glm::vec4 beddingPlaneNormalAndSpacingMeters{0.0f, 1.0f, 0.0f, 1.0f};
    // x: cleavageStepAmplitudeMeters, y: beddingPartingNotchDepthMeters, z: primaryJointStrength [0..1],
    // w: secondaryJointStrength [0..1].
    glm::vec4 cleavageModulationParameters{0.0f, 0.0f, 0.0f, 0.0f};
};

static_assert(sizeof(JointCleavageFrame) == 64U);
static_assert(alignof(JointCleavageFrame) == 16U);
static_assert(offsetof(JointCleavageFrame, primaryJointNormalAndSpacingMeters) == 0U);
static_assert(offsetof(JointCleavageFrame, secondaryJointNormalAndSpacingMeters) == 16U);
static_assert(offsetof(JointCleavageFrame, beddingPlaneNormalAndSpacingMeters) == 32U);
static_assert(offsetof(JointCleavageFrame, cleavageModulationParameters) == 48U);

} // namespace derivean::engine::breaklineMeshlets
