// Specialized low-VGPR 8x8 tile-binned Deferred Shading Pass for wet horizontal single-material terrain.
#define DERIVEAN_DEFERRED_TILE_QUAD_INPUT 1
#define DERIVEAN_DEFERRED_FAST_FROXEL_ONLY 1
#define DERIVEAN_DEFERRED_FAST_DAYLIGHT_TERRAIN_TILE 1
#define DERIVEAN_DEFERRED_TILE_ALLOW_WETNESS 1
#include "visibility-buffer/DeferredSurfaceShadingBody.slang"
