#pragma once

#include "planet-surface/fn/CachePlanetSurfaceExposureMetering.hpp"
#include "world/schema/CameraExposureAdaptationState.hpp"

#include <chrono>
#include <cstddef>
#include <cstdint>

namespace derivean::render::world {

// Per-renderer frame timing, landing generation commitment, and physical exposure adaptation clock state.
struct PlanetSurfaceClockAndExposureState {
    std::uint64_t currentLandingGeneration = 0U;
    std::uint64_t pendingLandingGeneration = 0U;
    std::uint64_t committedLandingGeneration = 0U;
    bool hasPendingLandingGeneration = false;
    bool hasCommittedLandingGeneration = false;
    std::size_t lastUploadedGeometryBytes = 0U;
    double lastGpuUploadMilliseconds = 0.0;
    double lastGpuEncodeMilliseconds = 0.0;
    CameraExposureAdaptationState exposureAdaptation{};
    detail::CachedSurfaceExposureMetering cachedExposureMetering{};
    std::chrono::steady_clock::time_point displayClockOrigin{};
    bool hasDisplayClockOrigin = false;
    std::chrono::steady_clock::time_point lastExposureFrameTimestamp{};
    bool hasExposureFrameTimestamp = false;
    float lastTargetCameraExposureScale = 0.94f;
    float lastCameraExposureScale = 0.94f;
};

} // namespace derivean::render::world
