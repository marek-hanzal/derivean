#pragma once

#include "world/schema/CameraExposureAdaptationState.hpp"

#include <chrono>
#include <cstddef>
#include <cstdint>

namespace derivean::render::world {

// Per-renderer frame timing, landing generation, and physical exposure adaptation clock state.
struct PlanetSurfaceClockAndExposureState {
    std::uint64_t currentLandingGeneration = 0U;
    std::size_t lastUploadedGeometryBytes = 0U;
    double lastGpuUploadMilliseconds = 0.0;
    double lastGpuEncodeMilliseconds = 0.0;
    CameraExposureAdaptationState exposureAdaptation{};
    std::chrono::steady_clock::time_point displayClockOrigin{};
    bool hasDisplayClockOrigin = false;
    std::chrono::steady_clock::time_point lastExposureFrameTimestamp{};
    bool hasExposureFrameTimestamp = false;
    float lastTargetCameraExposureScale = 0.94f;
    float lastCameraExposureScale = 0.94f;
};

} // namespace derivean::render::world
