#pragma once

#include <cstdint>

namespace derivean::render::horizonPanorama {

// Lightweight per-frame timing and coverage telemetry for the 50-250 km Horizon Panoramic Cache.
struct HorizonPanoramaTelemetry {
    double horizonPanoramaSlicePassMilliseconds = 0.0;
    double horizonPanoramaCompositeMilliseconds = 0.0;
    std::uint32_t horizonPanoramaCompletedSlices = 0U;
    std::uint32_t horizonPanoramaActivePixelCount = 0U;
};

} // namespace derivean::render::horizonPanorama
