#include "live-surface-time/fn/DayNightTimeScaleOperations.hpp"
#include "planet-surface/fn/SurfaceFlashlightSettings.hpp"
#include "planet/fn/BuildSurfacePlayerMarker.hpp"
#include "planet/service/PlanetControl.hpp"
#include "surface-destination/fn/SurfaceDestination.hpp"
#include "surface-explorer/constant/SurfaceExplorerSettings.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-flight-speed/fn/SurfaceFlightSpeed.hpp"
#include "surface-flow-patch/fn/EvaluateLocalFlowAttachmentPolicy.hpp"
#include "surface-player-collision/service/SurfacePlayerCollision.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <glm/geometric.hpp>
#include <memory>
#include <numbers>

namespace derivean::application {
namespace {

using namespace engine::surfaceExplorer;

} // namespace

PlanetControl::Result PlanetControl::turnSurface(double deltaYawRadians, double deltaPitchRadians) {
    auto& surface = surfaceSession_.surface;
    if (!surface.active) {
        return std::unexpected("Not in 3D surface mode.");
    }
    if (!std::isfinite(deltaYawRadians) || !std::isfinite(deltaPitchRadians)) {
        return std::unexpected("Camera turn angles must be finite.");
    }
    turnSurfaceExplorer(surface.explorer, deltaYawRadians, deltaPitchRadians);
    if (const auto status = read(); status.snapshot) {
        surface.playerMarker =
            buildSurfacePlayerMarker(surface.explorer, status.snapshot->reference.meanSurfaceRadiusMeters);
    }
    const std::uint64_t previousRevision = surfaceSession_.surfaceRevision;
    surface.surfaceRevision = ++surfaceSession_.surfaceRevision;
    if (surfaceSession_.hasSynchronizedSurfaceState &&
        surfaceSession_.lastSynchronizedSurfaceRevision == previousRevision) {
        surfaceSession_.lastSynchronizedSurfaceRevision = surfaceSession_.surfaceRevision;
    }
    invalidatePreparedFrame();
    return {};
}

PlanetControl::Result PlanetControl::setSurfaceOrientation(double yawRadians, double pitchRadians) {
    auto& surface = surfaceSession_.surface;
    if (!surface.active) {
        return std::unexpected("Not in 3D surface mode.");
    }
    if (!std::isfinite(yawRadians) || !std::isfinite(pitchRadians)) {
        return std::unexpected("Orientation angles must be finite.");
    }
    surface.explorer.yawRadians = std::remainder(yawRadians, 2.0 * std::numbers::pi);
    constexpr double pitchLimitRadians = 89.0 * std::numbers::pi / 180.0;
    surface.explorer.pitchRadians = std::clamp(pitchRadians, -pitchLimitRadians, pitchLimitRadians);
    if (const auto status = read(); status.snapshot) {
        surface.playerMarker =
            buildSurfacePlayerMarker(surface.explorer, status.snapshot->reference.meanSurfaceRadiusMeters);
    }
    const std::uint64_t previousRevision = surfaceSession_.surfaceRevision;
    surface.surfaceRevision = ++surfaceSession_.surfaceRevision;
    if (surfaceSession_.hasSynchronizedSurfaceState &&
        surfaceSession_.lastSynchronizedSurfaceRevision == previousRevision) {
        surfaceSession_.lastSynchronizedSurfaceRevision = surfaceSession_.surfaceRevision;
    }
    invalidatePreparedFrame();
    return {};
}

PlanetControl::Result PlanetControl::setSurfaceFlying(bool flying) {
    auto& surface = surfaceSession_.surface;
    if (!surface.active) {
        return std::unexpected("Not in 3D surface mode.");
    }
    if (surface.explorer.flying != flying) {
        engine::surfaceExplorer::toggleSurfaceFlight(surface.explorer);
        if (surface.explorer.flying) {
            surfaceSession_.pendingInitialVolumetricSettle = false;
        }
        surface.surfaceRevision = ++surfaceSession_.surfaceRevision;
        invalidatePreparedFrame();
    }
    return {};
}

PlanetControl::Result PlanetControl::toggleSurfaceFlight() {
    return setSurfaceFlying(!surfaceSession_.surface.explorer.flying);
}

PlanetControl::Result PlanetControl::adjustSurfaceCruiseSpeed(double wheelNotches) {
    auto& surface = surfaceSession_.surface;
    if (!surface.active) {
        return std::unexpected("Not in 3D surface mode.");
    }
    surface.cruiseMetersPerSecond = adjustSurfaceFlightSpeed(surface.cruiseMetersPerSecond, wheelNotches);
    surface.surfaceRevision = ++surfaceSession_.surfaceRevision;
    invalidatePreparedFrame();
    return {};
}

PlanetControl::Result PlanetControl::setSurfaceCruiseSpeed(double speedMetersPerSecond) {
    auto& surface = surfaceSession_.surface;
    if (!surface.active) {
        return std::unexpected("Not in 3D surface mode.");
    }
    if (!std::isfinite(speedMetersPerSecond) || speedMetersPerSecond < minimumFlightMetersPerSecond ||
        speedMetersPerSecond > maximumCruiseMetersPerSecond) {
        return std::unexpected("Cruise speed out of range [4, 120] m/s.");
    }
    surface.cruiseMetersPerSecond = speedMetersPerSecond;
    surface.surfaceRevision = ++surfaceSession_.surfaceRevision;
    invalidatePreparedFrame();
    return {};
}

PlanetControl::Result PlanetControl::setSurfaceFlashlightMode(render::world::SurfaceFlashlightMode mode) {
    auto& surface = surfaceSession_.surface;
    if (!surface.active) {
        return std::unexpected("Not in 3D surface mode.");
    }
    surface.flashlightMode = mode;
    surface.surfaceRevision = ++surfaceSession_.surfaceRevision;
    invalidatePreparedFrame();
    return {};
}

PlanetControl::Result PlanetControl::cycleSurfaceFlashlightMode() {
    return setSurfaceFlashlightMode(render::world::nextSurfaceFlashlightMode(surfaceSession_.surface.flashlightMode));
}

PlanetControl::Result PlanetControl::setSurfaceDayNightTimeScalePreset(
    engine::liveSurfaceTime::DayNightTimeScalePreset preset) {
    auto& surface = surfaceSession_.surface;
    if (!surface.active) {
        return std::unexpected("Not in 3D surface mode.");
    }
    const auto clampedPreset = engine::liveSurfaceTime::clampDayNightTimeScalePreset(preset);
    const bool playing = engine::liveSurfaceTime::isDayNightTimeScalePlaying(clampedPreset);
    const auto nextResumedPreset =
        playing
            ? clampedPreset
            : engine::liveSurfaceTime::resolveResumedDayNightTimeScalePreset(surface.resumedDayNightTimeScalePreset);
    if (surface.dayNightTimeScalePreset != clampedPreset || surface.liveTimePlaying != playing ||
        surface.resumedDayNightTimeScalePreset != nextResumedPreset) {
        surface.dayNightTimeScalePreset = clampedPreset;
        surface.liveTimePlaying = playing;
        surface.resumedDayNightTimeScalePreset = nextResumedPreset;
        surface.surfaceRevision = ++surfaceSession_.surfaceRevision;
        invalidatePreparedFrame();
    }
    return {};
}

PlanetControl::Result PlanetControl::stepSurfaceDayNightTimeScalePreset(int deltaSteps) {
    auto& surface = surfaceSession_.surface;
    if (!surface.active) {
        return std::unexpected("Not in 3D surface mode.");
    }
    return setSurfaceDayNightTimeScalePreset(
        engine::liveSurfaceTime::stepDayNightTimeScalePreset(surface.dayNightTimeScalePreset, deltaSteps));
}

PlanetControl::Result PlanetControl::setSurfaceLiveTimePlaying(bool playing) {
    auto& surface = surfaceSession_.surface;
    if (!surface.active) {
        return std::unexpected("Not in 3D surface mode.");
    }
    const auto targetPreset =
        playing ? engine::liveSurfaceTime::resolveResumedDayNightTimeScalePreset(surface.resumedDayNightTimeScalePreset)
                : engine::liveSurfaceTime::DayNightTimeScalePreset::Paused;
    return setSurfaceDayNightTimeScalePreset(targetPreset);
}

PlanetControl::Result PlanetControl::toggleSurfaceLiveTime() {
    return setSurfaceLiveTimePlaying(!surfaceSession_.surface.liveTimePlaying);
}

PlanetControl::Result PlanetControl::setSurfaceTemporalAntialiasingEnabled(bool enabled) {
    auto& surface = surfaceSession_.surface;
    if (!surface.active) {
        return std::unexpected("Not in 3D surface mode.");
    }
    if (surface.temporalAntialiasingEnabled != enabled) {
        surface.temporalAntialiasingEnabled = enabled;
        surface.surfaceRevision = ++surfaceSession_.surfaceRevision;
        invalidatePreparedFrame();
    }
    return {};
}

PlanetControl::Result PlanetControl::stepSurfaceMotion(const SurfaceMotion& motion, double deltaSeconds) {
    auto& surface = surfaceSession_.surface;
    if (!surface.active) {
        return std::unexpected("Not in 3D surface mode.");
    }
    if (!std::isfinite(deltaSeconds) || deltaSeconds < 0.0) {
        return std::unexpected("Motion duration must be finite and nonnegative.");
    }
    const auto status = read();
    if (!status.snapshot) {
        return std::unexpected("No planet available.");
    }
    if (!surfaceSession_.surfaceCollision) {
        surfaceSession_.surfaceCollision = std::make_unique<SurfacePlayerCollision>();
    }
    const auto& snapshot = *status.snapshot;
    const std::uint64_t snapshotMatterRevision = snapshot.revision();
    if (!surface.relief || surface.relief->sourceRunIdentity != snapshot.runIdentity ||
        surface.relief->sourceMatterRevision != snapshotMatterRevision) {
        synchronizeSurfaceWithSnapshot(snapshot);
    }
    SurfaceMotion effectiveMotion = motion;
    effectiveMotion.cruiseMetersPerSecond = surface.cruiseMetersPerSecond;
    const double radiusMeters = snapshot.reference.meanSurfaceRadiusMeters;
    const glm::dvec3 previousDirection = surfaceGroundDirection(surface.explorer, radiusMeters);
    const auto collisionStart = std::chrono::steady_clock::now();
    advanceSurfaceExplorer(*surfaceSession_.surfaceCollision, surface.explorer, effectiveMotion, radiusMeters,
                           surface.localGravityMetersPerSecondSquared, maximumSurfaceAltitudeMeters, deltaSeconds,
                           surface.relief.get(), ensureInteractiveWorkQueue());
    surfaceSession_.pendingInitialVolumetricSettle = false;
    if (deltaSeconds > 0.0) {
        surfaceSession_.motionSteppedSinceLiveStep = true;
    }
    surfaceSession_.lastSurfaceCollisionMilliseconds =
        std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - collisionStart).count();
    const glm::dvec3 nextDirection = surfaceGroundDirection(surface.explorer, radiusMeters);
    const double movedArcMeters =
        engine::surfaceFlowPatch::computeSphericalChordArcMeters(previousDirection, nextDirection, radiusMeters);
    surfaceSession_.lastHorizontalSpeedMetersPerSecond = engine::surfaceFlowPatch::smoothHorizontalSpeedMetersPerSecond(
        surfaceSession_.lastHorizontalSpeedMetersPerSecond, movedArcMeters, deltaSeconds,
        surfaceSession_.hasHorizontalMotionTimestamp);
    surfaceSession_.lastHorizontalMotionTimestamp = std::chrono::steady_clock::now();
    surfaceSession_.hasHorizontalMotionTimestamp = true;
    ++surfaceSession_.surfaceRevision;
    synchronizeSurfaceWithSnapshot(snapshot);
    if (viewport_.inspectorVisible) {
        refreshSurfaceSelection(snapshot);
    }
    invalidatePreparedFrame();
    return {};
}

} // namespace derivean::application
