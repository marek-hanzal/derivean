#pragma once

#include <cstddef>

namespace derivean::render::world {

// Strict per-frame progressive GPU upload ceiling so tile streaming never causes frame-time spikes.
inline constexpr double maximumProgressiveSurfaceGpuUploadMilliseconds = 1.5;

// Per-band progressive upload slices so Band A compaction/streaming never starves Band B or Fluid uploads.
inline constexpr double maximumProgressiveBandAGpuUploadMilliseconds = 0.85;
inline constexpr double guaranteedProgressiveBandBGpuUploadMilliseconds = 0.50;
inline constexpr double guaranteedProgressiveFluidGpuUploadMilliseconds = 0.15;

// Reserve headroom for progressive static/dynamic surface chunk and dynamic voxel/plume GPU uploads when active.
inline constexpr double progressiveStaticSurfaceUploadReserveMilliseconds = 0.35;

// Per-frame progressive byte cap for incremental 3D volumetric terrain brick appends.
inline constexpr std::size_t maximumProgressiveVolumetricUploadBytesPerFrame = 512U * 1024U;

} // namespace derivean::render::world
