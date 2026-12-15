#pragma once

#include "regional-surface-geometry/schema/SurfaceChunkSampling.hpp"
#include "surface-chunk-cache/schema/CachedSurfaceChunkGeometry.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"

namespace derivean::render::world {

void bakePlanetarySurfaceChunk(CachedSurfaceChunkGeometry& output, const SurfaceChunkSampling& sampling,
                               const engine::surfaceExplorer::SurfaceRelief& relief,
                               const engine::surfaceExplorer::PlanetarySurfaceRelief& planetary,
                               const engine::surfaceExplorer::SurfaceExplorer& explorer, double radiusMeters,
                               bool ignoreLocalFlow = false);

} // namespace derivean::render::world
