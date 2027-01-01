#pragma once

#include <glm/vec4.hpp>

namespace derivean::terrain::sparseSdf {

// Matches Slang CollisionBubbleUniforms (32 bytes).
struct alignas(16) CollisionBubbleUniforms {
    glm::vec4 originChartAndSpacingMeters{0.0f, 0.0f, 0.0f, 0.5f};
    glm::uvec4 gridDimensionsAndReserved{48U, 32U, 48U, 0U};
};

static_assert(sizeof(CollisionBubbleUniforms) == 32U && alignof(CollisionBubbleUniforms) == 16U);

} // namespace derivean::terrain::sparseSdf
