#pragma once

#include "regional-surface-geometry/schema/RegionalSurfaceGeometry.hpp"

namespace derivean::render::world {

// Run after packing the horizontal faces and before uploading the wall records.
void splitRegionalSurfaceWalls(RegionalSurfaceGeometry& geometry);

} // namespace derivean::render::world
