#pragma once

#include "surface-chunk-stream/schema/SurfaceChunkStream.hpp"

namespace derivean::engine::surfaceExplorer {

void updateSurfaceChunkStream(SurfaceChunkStream& stream, glm::dvec2 chartPositionMeters, double altitudeMeters = 0.0);

} // namespace derivean::engine::surfaceExplorer
