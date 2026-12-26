#pragma once

#include "surface-detail-textures/schema/SurfaceDetailHeightField.hpp"

namespace derivean::render::world {

// Layer 0: Interlocking crystalline Voronoi cleavage facets, hairline fracture network, and quartz/feldspar/biotite
// grain.
[[nodiscard]] SurfaceDetailHeightField generateGraniteGneissDetailField();

// Layer 2: Polygonal volcanic cooling joints, conchoidal splinter facets, vesicular micro-pits, and deep dark cracks.
[[nodiscard]] SurfaceDetailHeightField generateColumnarBasaltDetailField();

} // namespace derivean::render::world
