// Specialized Fast Froxel-Only Terrestrial PSO (~3.5k MSL lines, zero 3D cloud/cirrus/atmosphere raymarching,
// zero SplitMix64 magma Voronoi) for high Apple Silicon occupancy on terrestrial & airless terrain passes.
#define DERIVEAN_TERRAIN_FAST_FROXEL_ONLY 1
#include "planet-surface/VolumetricTerrainFragmentBody.slang"
