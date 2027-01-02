#pragma once

#include "planet-surface/fn/CachePlanetSurfaceExposureMetering.hpp"
#include "world/schema/CameraExposureAdaptationState.hpp"

#include <chrono>
#include <cstddef>
#include <cstdint>

namespace derivean::render::world {

// Cached circularly windowed soft-extrema local relief bounds keyed on the selected clipmap ring origin & revision.
struct CachedSurfaceWeatheringReliefBounds {
    std::uint64_t sourceRunIdentity = 0U;
    std::uint64_t reliefBaseRevision = 0U;
    std::uint32_t selectedRingIndex = 0U;
    std::int64_t originCellX = 0;
    std::int64_t originCellZ = 0;
    double floorElevationMeters = 0.0;
    double reliefSpanMeters = 0.0;
    bool valid = false;
};

// Cached planetary molten-cell presence scan keyed on run identity, matter revision, cell count, and solidus threshold.
struct CachedAmbientMoltenSkinScan {
    std::uint64_t sourceRunIdentity = 0U;
    std::uint64_t sourceMatterRevision = 0U;
    std::size_t cellCount = 0U;
    double solidusTemperatureKelvin = 0.0;
    bool anyMoltenPlanetaryCell = false;
    bool valid = false;
};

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
    CachedSurfaceWeatheringReliefBounds cachedWeatheringReliefBounds{};
    CachedAmbientMoltenSkinScan cachedAmbientMoltenSkinScan{};
    std::chrono::steady_clock::time_point displayClockOrigin{};
    bool hasDisplayClockOrigin = false;
    std::chrono::steady_clock::time_point lastExposureFrameTimestamp{};
    bool hasExposureFrameTimestamp = false;
    float lastTargetCameraExposureScale = 0.94f;
    float lastCameraExposureScale = 0.94f;
};

} // namespace derivean::render::world
