// Specialized low-VGPR tile-binned Deferred Shading Pass for steep dry triplanar terrain (zero moon/flashlight/wet/snow/molten).
#define DERIVEAN_DEFERRED_TILE_QUAD_INPUT 1
#define DERIVEAN_DEFERRED_FAST_FROXEL_ONLY 1
#define DERIVEAN_DEFERRED_FAST_DAYLIGHT_TERRAIN_TILE 1
#define DERIVEAN_DEFERRED_TILE_DUAL_MATERIAL 1
#define DERIVEAN_DEFERRED_TILE_FULL_TRIPLANAR 1
#include "visibility-buffer/DeferredSurfaceShadingBody.slang"
