#pragma once

#include <cstdint>

namespace derivean::render::visibilityBuffer {

// Per-frame Motion- & Fog-Guided Variable Rate Shading (VRS) tile-classification and coarse-pass telemetry.
struct VariableRateShadingTelemetry {
    std::uint32_t coarseVrsTileCount = 0U;
    std::uint32_t fullRateTileCount = 0U;
    double coarseVrsCoverageFraction = 0.0;
    double vrsPassMilliseconds = 0.0;
    bool variableRateShadingEnabled = false;
};

} // namespace derivean::render::visibilityBuffer
