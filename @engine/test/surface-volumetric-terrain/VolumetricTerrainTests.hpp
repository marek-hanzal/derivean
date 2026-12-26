#pragma once

namespace derivean::engine::test {

// Verifies 3D volumetric stratigraphic overhangs, smooth clay hills with sharp local cracks, 3D snow shedding &
// glacial blue ice continuity, watertight horizontal/vertical 4 m brick seams, horizon C1 taper, magma-ocean
// isolation, brick planning/LRU caching, and LOD0 brick bake & O(1) culling performance targets.
[[nodiscard]] bool checkSurfaceVolumetricTerrain();

} // namespace derivean::engine::test
