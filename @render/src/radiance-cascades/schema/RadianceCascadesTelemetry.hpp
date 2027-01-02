#pragma once

#include <cstddef>
#include <cstdint>

namespace derivean::render::radianceCascades {

// Read-only per-frame Radiance Cascades telemetry snapshot exposed to PlanetSurfaceRenderer and GPU contracts.
struct RadianceCascadesTelemetry {
    double radianceCascadesPassMilliseconds = 0.0;
    std::size_t allocatedGpuBytes = 0U;
    std::uint32_t textureAllocationCount = 0U;
    std::uint32_t cascadeCount = 0U;
    std::uint32_t baseProbeGridWidth = 0U;
    std::uint32_t baseProbeGridHeight = 0U;
    bool radianceCascadesEnabled = false;
    bool previousSceneColorReprojected = false;
};

} // namespace derivean::render::radianceCascades
