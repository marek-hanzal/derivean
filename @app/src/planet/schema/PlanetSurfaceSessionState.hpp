#pragma once

#include "planet/schema/PlanetSurfaceFrame.hpp"
#include "surface-inspection/schema/LiveMesoInspectionSampler.hpp"
#include "surface-player-collision/schema/LocalSignedDistanceCollisionField.hpp"
#include "surface-player-collision/service/SurfacePlayerCollision.hpp"
#include "surface-relief/schema/LiveMesoElevationChannel.hpp"
#include "surface-session/schema/SurfaceTimeTransitionState.hpp"
#include "temporal-super-resolution/schema/TemporalSuperResolutionTelemetry.hpp"

#include <chrono>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <memory>
#include <optional>
#include <string>

namespace derivean::application {

struct SurfaceRenderStatistics {
    std::size_t visibleChunkCount = 0U;
    std::uint32_t heightfieldChunkCount = 0U;
    std::size_t activeVolumetricTileCount = 0U;
    std::size_t activeFluidTileCount = 0U;
    std::size_t activeTerrainTriangleCount = 0U;
    std::size_t activeTerrainDrawCallCount = 0U;
    double lastTileBakeMilliseconds = 0.0;
    double lastGpuEncodeMilliseconds = 0.0;
    render::temporalSuperResolution::TemporalSuperResolutionTelemetry temporalSuperResolution{};
};

struct PlanetSurfaceSessionState {
    PlanetSurfaceFrame surface{};
    std::unique_ptr<engine::surfaceExplorer::SurfacePlayerCollision> surfaceCollision;
    std::uint64_t surfaceRevision = 0U;
    std::uint64_t surfaceLandingGeneration = 0U;
    std::uint64_t lastSynchronizedRunIdentity = 0U;
    std::uint64_t lastSynchronizedSnapshotRevision = 0U;
    std::uint64_t lastSynchronizedSurfaceRevision = 0U;
    bool hasSynchronizedSurfaceState = false;
    SurfaceRenderStatistics renderStatistics{};
    double lastSurfaceCollisionMilliseconds = 0.0;
    bool motionSteppedSinceLiveStep = false;
    bool pendingInitialVolumetricSettle = false;
    double lastHorizontalSpeedMetersPerSecond = 0.0;
    std::chrono::steady_clock::time_point lastHorizontalMotionTimestamp{};
    bool hasHorizontalMotionTimestamp = false;
    engine::surfaceSession::SurfaceTimeTransitionRequest pendingTimeTransition{};
    std::optional<std::string> pendingTimeTransitionError{};
    std::function<engine::surfaceInspection::LiveMesoInspectionSampler()> liveMesoSamplerProvider;
    std::shared_ptr<engine::surfaceExplorer::LiveMesoElevationChannel> liveMesoElevationChannel =
        std::make_shared<engine::surfaceExplorer::LiveMesoElevationChannel>();
    std::shared_ptr<const engine::surfaceExplorer::LocalSignedDistanceCollisionField> latestBandASignedDistanceField;
};

} // namespace derivean::application
