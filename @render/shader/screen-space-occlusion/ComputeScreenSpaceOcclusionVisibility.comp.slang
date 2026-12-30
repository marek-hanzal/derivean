// Half-resolution GTAO compute shader reading the unified Visibility Buffer RWStructuredBuffer<uint> depth directly
// so hardware terrain, instances, sea ice, dynamic voxels, and future SDF/3D surfels all share identical GTAO.
#define DERIVEAN_OCCLUSION_VISIBILITY_DEPTH_BUFFER 1
#include "screen-space-occlusion/ScreenSpaceOcclusionBody.slang"
