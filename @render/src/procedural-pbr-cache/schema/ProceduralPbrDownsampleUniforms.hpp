#pragma once

#include <cstddef>
#include <glm/vec4.hpp>

namespace derivean::render::proceduralPbrCache {

// Matches Slang ProceduralPbrDownsampleUniforms (32 bytes, 2 x 16B std140) consumed by
// DownsampleProceduralPbrMips.comp.
struct alignas(16) ProceduralPbrDownsampleUniforms {
    // x = sourceExtent, y = mipLevelsToEmit (1..4), z = writeNextScratchFlag, w = reserved.
    glm::uvec4 sourceExtentAndOptions{128U, 4U, 1U, 0U};
    // x = firstDestinationExtent, y = secondDestinationExtent, z = thirdDestinationExtent, w = fourthDestinationExtent.
    glm::uvec4 destinationExtents{64U, 32U, 16U, 8U};
};

static_assert(sizeof(ProceduralPbrDownsampleUniforms) == 32U && alignof(ProceduralPbrDownsampleUniforms) == 16U);
static_assert(offsetof(ProceduralPbrDownsampleUniforms, destinationExtents) == 16U);

} // namespace derivean::render::proceduralPbrCache
