#pragma once

#include "surface-clutter/schema/SurfaceClutterArchetypeAtlas.hpp"

namespace derivean::engine::surfaceClutter {

// Deterministically generates the 16-archetype x 3-LOD static geological clutter mesh atlas (angular talus blocks,
// water-worn river/coastal cobbles, stratified cliff slabs, and multi-stone rooted pebble clusters; < 256 KiB total).
[[nodiscard]] SurfaceClutterArchetypeAtlas buildSurfaceClutterArchetypeAtlas();

// Returns a lazily-initialized process-lifetime shared copy of the deterministic clutter archetype atlas.
[[nodiscard]] const SurfaceClutterArchetypeAtlas& acquireSharedSurfaceClutterArchetypeAtlas();

} // namespace derivean::engine::surfaceClutter
