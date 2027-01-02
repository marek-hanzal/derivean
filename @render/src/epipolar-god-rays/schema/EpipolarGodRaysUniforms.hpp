#pragma once

#include <cstddef>
#include <glm/vec4.hpp>

namespace derivean::render::epipolarGodRays {

// Exact 80-byte (5 x 16B std140) C++ mirror of Slang EpipolarGodRaysUniforms.
struct EpipolarGodRaysUniforms {
    glm::vec4 sunHomogeneousAndWeight{0.0f, 0.0f, 1.0f, 0.0f};
    glm::vec4 sunScreenNormalizedAndParameters{0.0f, 0.0f, 14000.0f, 1.0f};
    glm::uvec4 exitEdgeSliceOffsets{0U, 128U, 256U, 384U};
    glm::uvec4 exitEdgeSliceCounts{128U, 128U, 128U, 128U};
    glm::uvec4 featureFlagsAndReserved{0U, 0U, 20U, 0U};
};

static_assert(sizeof(EpipolarGodRaysUniforms) == 80U, "EpipolarGodRaysUniforms must match std140 80-byte layout");
static_assert(alignof(EpipolarGodRaysUniforms) <= 16U, "EpipolarGodRaysUniforms alignment must stay within 16 bytes");

} // namespace derivean::render::epipolarGodRays
