// Half-resolution 2x2 coarse VRS tile shading pass for wet horizontal single-material terrain (4x fewer evaluations).
#define DERIVEAN_DEFERRED_TILE_QUAD_INPUT 1
#define DERIVEAN_DEFERRED_FAST_FROXEL_ONLY 1
#define DERIVEAN_DEFERRED_FAST_DAYLIGHT_TERRAIN_TILE 1
#define DERIVEAN_DEFERRED_TILE_ALLOW_WETNESS 1
#define DERIVEAN_DEFERRED_COARSE_VRS_HALF_RES 1
#include "visibility-buffer/DeferredSurfaceShadingBody.slang"
