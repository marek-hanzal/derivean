#pragma once

#include "surface-relief/schema/SurfaceVoxelColumn.hpp"

#include <cstdint>
#include <glm/vec4.hpp>
#include <optional>

namespace derivean::render::world {

struct SurfaceChunkSampling {
    glm::vec4 chunk;
    std::uint32_t commonCell;
    std::optional<engine::surfaceExplorer::SurfaceVoxelColumn> uniformColumn;
};

} // namespace derivean::render::world
