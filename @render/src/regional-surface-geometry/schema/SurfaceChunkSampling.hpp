#pragma once

#include "regional-surface-geometry/schema/SampledSurfaceCell.hpp"
#include "surface-relief/schema/OceanAndSeaIceSurfaceDecomposition.hpp"

#include <cstdint>
#include <glm/vec4.hpp>
#include <optional>

namespace derivean::render::world {

struct SurfaceChunkSampling {
    glm::vec4 chunk{};
    std::uint32_t hintTriangleIndex = 0U;
    std::optional<SampledSurfaceCell> uniformCell{};
    engine::surfaceExplorer::OceanAndSeaIceSurfaceDecomposition uniformOceanDecomposition{};
};

} // namespace derivean::render::world
