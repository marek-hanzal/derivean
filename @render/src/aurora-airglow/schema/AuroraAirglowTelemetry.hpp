#pragma once

#include <cstddef>
#include <cstdint>

namespace derivean::render::auroraAirglow {

// Read-only per-frame execution and memory telemetry for the physically-based aurora and night-sky airglow passes.
struct AuroraAirglowTelemetry {
    double auroraAirglowEncodeMilliseconds = 0.0;
    std::uint32_t layerWidthPixels = 0U;
    std::uint32_t layerHeightPixels = 0U;
    std::size_t allocatedGpuBytes = 0U;
    bool auroraAirglowActive = false;
};

} // namespace derivean::render::auroraAirglow
