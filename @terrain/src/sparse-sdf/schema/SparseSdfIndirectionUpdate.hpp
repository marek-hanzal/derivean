#pragma once

#include "sparse-sdf/constant/SparseSdfConstants.hpp"

#include <glm/vec4.hpp>

namespace derivean::terrain::sparseSdf {

// Matches Slang SparseSdfIndirectionUpdate (16 bytes).
struct alignas(16) SparseSdfIndirectionUpdate {
    glm::uvec4 texelCoordinateAndValue{0U, 0U, 0U, sparseSdfBrickEmptyAirSentinel};
};

static_assert(sizeof(SparseSdfIndirectionUpdate) == 16U && alignof(SparseSdfIndirectionUpdate) == 16U);

} // namespace derivean::terrain::sparseSdf
