#pragma once

#include <cstddef>
#include <cstdint>

namespace derivean::render::volumetricFog {

// Read-only runtime telemetry snapshot reported by VolumetricFogRenderer for profiler HUD, MCP diagnostics, and GPU
// contract verification.
struct VolumetricFogTelemetry {
    double volumetricFogPassMilliseconds = 0.0;
    std::size_t allocatedGpuBytes = 0U;
    std::uint32_t activeLocalLightCount = 0U;
    std::uint32_t volumeAllocationCount = 0U;
    bool volumetricFogActive = false;
    bool temporalHistoryReprojected = false;
};

} // namespace derivean::render::volumetricFog
