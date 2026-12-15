#pragma once

#include "regional-surface-geometry/schema/SampledSurfaceCell.hpp"

#include <cstdint>
#include <glm/vec4.hpp>
#include <optional>

namespace derivean::render::world {

struct SurfaceChunkSampling {
    glm::vec4 chunk{};
    std::uint32_t hintTriangleIndex = 0U;
    std::optional<SampledSurfaceCell> uniformCell{};
};

} // namespace derivean::render::world
