#pragma once

#include "gpu/type/GpuSurfaceProbeResult.hpp"

namespace derivean::engine::player {

// Evaluates solid capsule support at the foot elevation supplied by the landing probe.
bool hasPlayerSupportAtLandingHeight(const gpu::GpuSurfaceProbeResult& probe) noexcept;

} // namespace derivean::engine::player
