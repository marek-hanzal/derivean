#pragma once

#include "surface-chunk-cache/schema/SurfaceChunkCullingCache.hpp"
#include "surface-chunk-stream/schema/SurfaceChunkStream.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-explorer/schema/SurfaceExplorerView.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"

#include <glm/vec4.hpp>
#include <vector>

namespace derivean::core {
class WorkQueue;
}

namespace derivean::render::world {

void selectVisibleSurfaceChunks(const engine::surfaceExplorer::SurfaceChunkStream& stream,
                                const engine::surfaceExplorer::SurfaceExplorerView& view, double planetRadiusMeters,
                                double tangentOfHalfViewAngle, double aspectRatio, std::vector<glm::vec4>& visible,
                                const engine::surfaceExplorer::SurfaceRelief* relief = nullptr,
                                const engine::surfaceExplorer::SurfaceExplorer* explorer = nullptr,
                                SurfaceChunkCullingCache* cullingCache = nullptr, core::WorkQueue* workQueue = nullptr);

} // namespace derivean::render::world
