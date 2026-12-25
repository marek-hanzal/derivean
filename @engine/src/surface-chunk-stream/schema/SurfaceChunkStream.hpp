#pragma once

#include "surface-chunk-stream/schema/SurfaceChunk.hpp"
#include "surface-chunk-stream/schema/SurfaceChunkQuadtreeNodeKey.hpp"

#include <glm/vec2.hpp>
#include <vector>

namespace derivean::engine::surfaceExplorer {

struct SurfaceChunkStream {
    glm::ivec2 centerMeters{};
    int altitudeFloorMeters = 0;
    glm::dvec2 lastObserverChartMeters{};
    double lastObserverAltitudeMeters = 0.0;
    bool hasInitializedQuadtree = false;
    std::vector<SurfaceChunkQuadtreeNodeKey> previousSplitNodeKeys;
    std::vector<SurfaceChunk> chunks;
};

} // namespace derivean::engine::surfaceExplorer
