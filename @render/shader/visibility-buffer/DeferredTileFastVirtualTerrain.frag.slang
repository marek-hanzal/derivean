// Specialized ultra-low-VGPR 32x32 tile-binned Deferred Shading Pass for 100% Sparse Virtual Terrain hit tiles
// (zero analytic PBR, zero procedural weathering, zero wetness, zero moon/flashlight/SDF/surfel/voxel/fluid/clay).
#define DERIVEAN_DEFERRED_TILE_QUAD_INPUT 1
#define DERIVEAN_DEFERRED_FAST_FROXEL_ONLY 1
#define DERIVEAN_DEFERRED_FAST_DAYLIGHT_TERRAIN_TILE 1
#define DERIVEAN_DEFERRED_TILE_VIRTUAL_TERRAIN_ONLY 1
#include "visibility-buffer/DeferredSurfaceShadingBody.slang"
