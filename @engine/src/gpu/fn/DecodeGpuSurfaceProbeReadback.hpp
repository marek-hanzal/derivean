#pragma once

#include "gpu/type/GpuSurfaceProbeResult.hpp"

namespace derivean::engine::gpu {

bool decodeGpuSurfaceProbeReadback(const void* mappedReadback, GpuSurfaceProbeResult& probe) noexcept;

} // namespace derivean::engine::gpu
