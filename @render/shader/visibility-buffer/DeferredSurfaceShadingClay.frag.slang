// Specialized Lightweight Clay-Mode Fullscreen Deferred Shading Pass (zero triplanar PBR, zero weathering, zero 3D
// clouds/eclipse) for maximal Apple Silicon VGPR occupancy and >= 90 FPS Retina Clay lookdev.
#define DERIVEAN_DEFERRED_FAST_FROXEL_ONLY 1
#define DERIVEAN_DEFERRED_CLAY_ONLY 1
#include "visibility-buffer/DeferredSurfaceShadingBody.slang"
