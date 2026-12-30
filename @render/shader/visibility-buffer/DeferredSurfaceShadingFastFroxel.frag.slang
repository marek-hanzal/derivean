// Specialized Fast Froxel-Only Fullscreen Deferred Shading Pass (zero 3D cloud/cirrus/atmosphere raymarching,
// zero SplitMix64 magma Voronoi) for high Apple Silicon occupancy on terrestrial & airless scenes.
#define DERIVEAN_DEFERRED_FAST_FROXEL_ONLY 1
#include "visibility-buffer/DeferredSurfaceShadingBody.slang"
