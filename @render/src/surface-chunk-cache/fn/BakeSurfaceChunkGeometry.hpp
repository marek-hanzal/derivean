#pragma once

#include "regional-surface-geometry/schema/SampledSurfaceCell.hpp"
#include "surface-chunk-cache/schema/CachedSurfaceChunkGeometry.hpp"

#include <glm/vec4.hpp>

namespace derivean::render::world {

void updateEstimatedSurfaceChunkBytes(CachedSurfaceChunkGeometry& output) noexcept;

void bakeUniformSurfaceChunk(CachedSurfaceChunkGeometry& output, glm::vec4 chunk, const SampledSurfaceCell& cell);

} // namespace derivean::render::world
