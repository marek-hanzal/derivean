// Tile-binned Clay-Mode Deferred Shading Pass skipping empty-sky 8x8 tiles cleanly.
#define DERIVEAN_DEFERRED_TILE_QUAD_INPUT 1
#define DERIVEAN_DEFERRED_FAST_FROXEL_ONLY 1
#define DERIVEAN_DEFERRED_CLAY_ONLY 1
#include "visibility-buffer/DeferredSurfaceShadingBody.slang"
