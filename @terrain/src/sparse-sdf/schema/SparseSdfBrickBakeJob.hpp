#pragma once

#include <glm/vec4.hpp>

namespace derivean::terrain::sparseSdf {

// Matches Slang SparseSdfBrickBakeJob (32 bytes, 2 x 16B).
struct alignas(16) SparseSdfBrickBakeJob {
    glm::ivec4 brickOriginAndRing{0, 0, 0, 0};
    glm::uvec4 atlasSlotAndFlags{0U, 0U, 0U, 0U};
};

static_assert(sizeof(SparseSdfBrickBakeJob) == 32U && alignof(SparseSdfBrickBakeJob) == 16U);

} // namespace derivean::terrain::sparseSdf
