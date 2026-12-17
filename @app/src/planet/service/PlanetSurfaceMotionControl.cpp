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
#include <numbers>

namespace derivean::application {
namespace {

using namespace engine::surfaceExplorer;

} // namespace

PlanetControl::Result PlanetControl::turnSurface(double deltaYawRadians, double deltaPitchRadians) {
    if (!surface_.active) {
        return std::unexpected("Not in 3D surface mode.");
    }
    if (!std::isfinite(deltaYawRadians) || !std::isfinite(deltaPitchRadians)) {
        return std::unexpected("Camera turn angles must be finite.");
    }
    turnSurfaceExplorer(surface_.explorer, deltaYawRadians, deltaPitchRadians);
    if (const auto status = read(); status.snapshot) {
        surface_.playerMarker =
            buildSurfacePlayerMarker(surface_.explorer, status.snapshot->reference.meanSurfaceRadiusMeters);
    }
    ++surfaceRevision_;
    surface_.surfaceRevision = surfaceRevision_;
    prepared_.reset();
    return {};
}

PlanetControl::Result PlanetControl::setSurfaceOrientation(double yawRadians, double pitchRadians) {
    if (!surface_.active) {
        return std::unexpected("Not in 3D surface mode.");
    }
    if (!std::isfinite(yawRadians) || !std::isfinite(pitchRadians)) {
        return std::unexpected("Orientation angles must be finite.");
    }
    surface_.explorer.yawRadians = std::remainder(yawRadians, 2.0 * std::numbers::pi);
    constexpr double pitchLimitRadians = 89.0 * std::numbers::pi / 180.0;
    surface_.explorer.pitchRadians = std::clamp(pitchRadians, -pitchLimitRadians, pitchLimitRadians);
    if (const auto status = read(); status.snapshot) {
        surface_.playerMarker =
            buildSurfacePlayerMarker(surface_.explorer, status.snapshot->reference.meanSurfaceRadiusMeters);
    }
    ++surfaceRevision_;
    surface_.surfaceRevision = surfaceRevision_;
    prepared_.reset();
    return {};
}

PlanetControl::Result PlanetControl::setSurfaceFlying(bool flying) {
    if (!surface_.active) {
        return std::unexpected("Not in 3D surface mode.");
    }
    if (surface_.explorer.flying != flying) {
        engine::surfaceExplorer::toggleSurfaceFlight(surface_.explorer);
        ++surfaceRevision_;
        surface_.surfaceRevision = surfaceRevision_;
        prepared_.reset();
    }
    return {};
}

PlanetControl::Result PlanetControl::toggleSurfaceFlight() {
    return setSurfaceFlying(!surface_.explorer.flying);
}

PlanetControl::Result PlanetControl::adjustSurfaceCruiseSpeed(double wheelNotches) {
    if (!surface_.active) {
        return std::unexpected("Not in 3D surface mode.");
    }
    surface_.cruiseMetersPerSecond = adjustSurfaceFlightSpeed(surface_.cruiseMetersPerSecond, wheelNotches);
    ++surfaceRevision_;
    surface_.surfaceRevision = surfaceRevision_;
    prepared_.reset();
    return {};
}

PlanetControl::Result PlanetControl::setSurfaceCruiseSpeed(double speedMetersPerSecond) {
    if (!surface_.active) {
        return std::unexpected("Not in 3D surface mode.");
    }
    if (!std::isfinite(speedMetersPerSecond) || speedMetersPerSecond < minimumFlightMetersPerSecond ||
        speedMetersPerSecond > maximumCruiseMetersPerSecond) {
        return std::unexpected("Cruise speed out of range [1, 2000] m/s.");
    }
    surface_.cruiseMetersPerSecond = speedMetersPerSecond;
    ++surfaceRevision_;
    surface_.surfaceRevision = surfaceRevision_;
    prepared_.reset();
    return {};
}

PlanetControl::Result PlanetControl::setSurfaceVoxelGrid(bool visible) {
    surface_.showVoxelGrid = visible;
    ++surfaceRevision_;
    surface_.surfaceRevision = surfaceRevision_;
    prepared_.reset();
    return {};
}

PlanetControl::Result PlanetControl::toggleSurfaceVoxelGrid() {
    return setSurfaceVoxelGrid(!surface_.showVoxelGrid);
}

PlanetControl::Result PlanetControl::setSurfaceFlashlightMode(render::world::SurfaceFlashlightMode mode) {
    if (!surface_.active) {
        return std::unexpected("Not in 3D surface mode.");
    }
    surface_.flashlightMode = mode;
    ++surfaceRevision_;
    surface_.surfaceRevision = surfaceRevision_;
    prepared_.reset();
    return {};
}

PlanetControl::Result PlanetControl::cycleSurfaceFlashlightMode() {
    return setSurfaceFlashlightMode(render::world::nextSurfaceFlashlightMode(surface_.flashlightMode));
}

PlanetControl::Result PlanetControl::setSurfaceLiveTimePlaying(bool playing) {
    if (!surface_.active) {
        return std::unexpected("Not in 3D surface mode.");
    }
    if (surface_.liveTimePlaying != playing) {
        surface_.liveTimePlaying = playing;
        surface_.surfaceRevision = ++surfaceRevision_;
        prepared_.reset();
    }
    return {};
}

PlanetControl::Result PlanetControl::toggleSurfaceLiveTime() {
    return setSurfaceLiveTimePlaying(!surface_.liveTimePlaying);
}

PlanetControl::Result PlanetControl::stepSurfaceMotion(const SurfaceMotion& motion, double deltaSeconds) {
    if (!surface_.active) {
        return std::unexpected("Not in 3D surface mode.");
    }
    if (!std::isfinite(deltaSeconds) || deltaSeconds < 0.0) {
        return std::unexpected("Motion duration must be finite and nonnegative.");
    }
    const auto status = read();
    if (!status.snapshot) {
        return std::unexpected("No planet available.");
    }
    if (!surfaceCollision_) {
        surfaceCollision_ = std::make_unique<SurfacePlayerCollision>();
    }
    const auto& snapshot = *status.snapshot;
    const std::uint64_t snapshotMatterRevision =
        (snapshot.sample && snapshot.sample->matter && snapshot.sample->matter->fields)
            ? snapshot.sample->matter->fields->revision
            : 0U;
    if (!surface_.relief || surface_.relief->sourceRunIdentity != snapshot.runIdentity ||
        surface_.relief->sourceMatterRevision != snapshotMatterRevision) {
        synchronizeSurfaceWithSnapshot(snapshot);
    }
    SurfaceMotion effectiveMotion = motion;
    effectiveMotion.cruiseMetersPerSecond = surface_.cruiseMetersPerSecond;
    const double radiusMeters = snapshot.reference.meanSurfaceRadiusMeters;
    const glm::dvec3 previousDirection = surfaceGroundDirection(surface_.explorer, radiusMeters);
    const auto collisionStart = std::chrono::steady_clock::now();
    advanceSurfaceExplorer(*surfaceCollision_, surface_.explorer, effectiveMotion, radiusMeters,
                           surface_.localGravityMetersPerSecondSquared, maximumSurfaceAltitudeMeters, deltaSeconds,
                           surface_.relief.get());
    if (deltaSeconds > 0.0) {
        surfaceMotionSteppedSinceLiveStep_ = true;
    }
    lastSurfaceCollisionMilliseconds_ =
        std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - collisionStart).count();
    const glm::dvec3 nextDirection = surfaceGroundDirection(surface_.explorer, radiusMeters);
    const double movedArcMeters =
        engine::surfaceFlowPatch::computeSphericalChordArcMeters(previousDirection, nextDirection, radiusMeters);
    lastSurfaceHorizontalSpeedMetersPerSecond_ = engine::surfaceFlowPatch::smoothHorizontalSpeedMetersPerSecond(
        lastSurfaceHorizontalSpeedMetersPerSecond_, movedArcMeters, deltaSeconds, hasSurfaceHorizontalMotionTimestamp_);
    lastSurfaceHorizontalMotionTimestamp_ = std::chrono::steady_clock::now();
    hasSurfaceHorizontalMotionTimestamp_ = true;
    ++surfaceRevision_;
    synchronizeSurfaceWithSnapshot(snapshot);
    refreshSurfaceSelection(snapshot);
    prepared_.reset();
    return {};
}

} // namespace derivean::application
