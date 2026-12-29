#pragma once

#include <cstddef>

namespace derivean::render::world {

// Strict per-frame progressive GPU upload ceiling so tile streaming never causes frame-time spikes.
inline constexpr double maximumProgressiveSurfaceGpuUploadMilliseconds = 1.5;

// Reserve headroom for progressive static/dynamic surface chunk and dynamic voxel/plume GPU uploads when active.
inline constexpr double progressiveStaticSurfaceUploadReserveMilliseconds = 0.35;

// Per-frame progressive byte cap for newly packed 3D volumetric terrain bricks.
inline constexpr std::size_t maximumProgressiveVolumetricUploadBytesPerFrame = 512U * 1024U;

} // namespace derivean::render::world
