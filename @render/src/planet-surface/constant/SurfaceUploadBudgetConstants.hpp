#pragma once

#include <cstddef>

namespace derivean::render::world {

// Per-frame progressive GPU upload ceiling balancing fast streaming convergence with smooth interactive frame times.
inline constexpr double maximumProgressiveSurfaceGpuUploadMilliseconds = 3.5;

// Per-band progressive upload slices so Band A compaction/streaming never starves Band B or Fluid uploads.
inline constexpr double maximumProgressiveBandAGpuUploadMilliseconds = 2.50;
inline constexpr double guaranteedProgressiveBandBGpuUploadMilliseconds = 0.75;
inline constexpr double guaranteedProgressiveFluidGpuUploadMilliseconds = 0.25;

// Reserve headroom for progressive static/dynamic surface chunk and dynamic voxel/plume GPU uploads when active.
inline constexpr double progressiveStaticSurfaceUploadReserveMilliseconds = 0.35;

// Per-frame progressive byte cap for incremental 3D volumetric terrain brick appends.
inline constexpr std::size_t maximumProgressiveVolumetricUploadBytesPerFrame = 3'072U * 1024U;

} // namespace derivean::render::world
