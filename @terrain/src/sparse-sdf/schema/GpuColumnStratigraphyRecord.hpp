#pragma once

#include "sparse-sdf/constant/SparseSdfConstants.hpp"
#include "sparse-sdf/schema/GpuGeologicalHorizon.hpp"

#include <array>
#include <glm/vec4.hpp>

namespace derivean::terrain::sparseSdf {

// Matches Slang GpuColumnStratigraphyRecord (528 bytes = 16B header + 16 x 32B horizons).
struct alignas(16) GpuColumnStratigraphyRecord {
    glm::uvec4 header{0U, 0U, 0U, 0U};
    std::array<GpuGeologicalHorizon, sparseSdfMaximumHorizons> horizons{};
};

static_assert(sizeof(GpuColumnStratigraphyRecord) == 528U && alignof(GpuColumnStratigraphyRecord) == 16U);

} // namespace derivean::terrain::sparseSdf
