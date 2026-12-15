#pragma once

#include "regional-surface-geometry/schema/RegionalSurfaceGeometry.hpp"

namespace derivean::render::world {

// Run after packing horizontal faces and before uploading wall records so shared wall endpoints match identically.
void splitRegionalSurfaceWalls(RegionalSurfaceGeometry& geometry);

} // namespace derivean::render::world
