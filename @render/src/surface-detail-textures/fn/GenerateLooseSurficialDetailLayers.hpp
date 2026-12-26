#pragma once

#include "surface-detail-textures/schema/SurfaceDetailHeightField.hpp"

namespace derivean::render::world {

// Layer 4: Multi-scale Voronoi-packed sharp angular rock clasts (coarse/medium/fine) with deep inter-clast pockets.
[[nodiscard]] SurfaceDetailHeightField generateTalusScreeClastsDetailField();

// Layer 5: Height-stratified humus crumbs, damp soil crevices [0..0.38], embedded pebbles, and fibrous turf
// [0.45..1.0].
[[nodiscard]] SurfaceDetailHeightField generateSoilLoamTurfDetailField();

} // namespace derivean::render::world
