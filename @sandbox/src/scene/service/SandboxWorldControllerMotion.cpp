#include "scene/service/SandboxWorldController.hpp"

#include "planet-surface/fn/SurfaceFlashlightSettings.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-flight-speed/fn/SurfaceFlightSpeed.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>
#include <utility>

namespace derivean::sandbox {

SandboxWorldController::Result SandboxWorldController::stepMotion(const engine::surfaceExplorer::SurfaceMotion& motion,
                                                                  double deltaSeconds) {
    if (!isInitialized()) {
        return std::unexpected("Sandbox world is not initialized.");
    }
    if (!std::isfinite(deltaSeconds) || deltaSeconds < 0.0) {
        return std::unexpected("Motion duration must be finite and nonnegative.");
    }
    if (surfaceCollision_ == nullptr) {
        surfaceCollision_ = std::make_unique<engine::surfaceExplorer::SurfacePlayerCollision>();
    }
    engine::surfaceExplorer::SurfaceMotion effectiveMotion = motion;
    effectiveMotion.cruiseMetersPerSecond = cruiseMetersPerSecond_;
    engine::surfaceExplorer::advanceSurfaceExplorer(
        *surfaceCollision_, explorer_, effectiveMotion, planetRadiusMeters(), localGravityMetersPerSecondSquared_,
        engine::surfaceExplorer::maximumSurfaceAltitudeMeters, deltaSeconds, relief_.get(), workQueue_.get());
    pendingInitialVolumetricSettle_ = false;
    refreshGroundReadings();
    return {};
}

SandboxWorldController::Result SandboxWorldController::turn(double deltaYawRadians, double deltaPitchRadians) {
    if (!std::isfinite(deltaYawRadians) || !std::isfinite(deltaPitchRadians)) {
        return std::unexpected("Camera turn angles must be finite.");
    }
    engine::surfaceExplorer::turnSurfaceExplorer(explorer_, deltaYawRadians, deltaPitchRadians);
    return {};
}

SandboxWorldController::Result SandboxWorldController::setOrientation(double yawRadians, double pitchRadians) {
    if (!std::isfinite(yawRadians) || !std::isfinite(pitchRadians)) {
        return std::unexpected("Orientation angles must be finite.");
    }
    constexpr double pitchLimitRadians = 89.0 * std::numbers::pi / 180.0;
    explorer_.yawRadians = std::remainder(yawRadians, 2.0 * std::numbers::pi);
    explorer_.pitchRadians = std::clamp(pitchRadians, -pitchLimitRadians, pitchLimitRadians);
    return {};
}

SandboxWorldController::Result SandboxWorldController::setFlying(bool flying) {
    if (explorer_.flying != flying) {
        engine::surfaceExplorer::toggleSurfaceFlight(explorer_);
        if (explorer_.flying) {
            pendingInitialVolumetricSettle_ = false;
        }
    }
    return {};
}

SandboxWorldController::Result SandboxWorldController::toggleFlight() {
    return setFlying(!explorer_.flying);
}

SandboxWorldController::Result SandboxWorldController::setAltitudeMeters(double altitudeMeters) {
    if (!std::isfinite(altitudeMeters) || altitudeMeters < 0.0) {
        return std::unexpected("Altitude must be finite and nonnegative.");
    }
    const double clampedAltitudeMeters =
        std::min(altitudeMeters, engine::surfaceExplorer::maximumSurfaceAltitudeMeters);
    explorer_.hasAbsoluteFlightElevation = false;
    explorer_.synchronizedFlightAltitudeMeters = 0.0;
    explorer_.altitudeMeters = clampedAltitudeMeters;
    if (clampedAltitudeMeters > 0.0 && !explorer_.flying) {
        engine::surfaceExplorer::toggleSurfaceFlight(explorer_);
        explorer_.hasAbsoluteFlightElevation = false;
        explorer_.synchronizedFlightAltitudeMeters = 0.0;
        explorer_.altitudeMeters = clampedAltitudeMeters;
    }
    refreshGroundReadings();
    return {};
}

SandboxWorldController::Result SandboxWorldController::setCruiseSpeed(double speedMetersPerSecond) {
    if (!std::isfinite(speedMetersPerSecond) ||
        speedMetersPerSecond < engine::surfaceExplorer::minimumFlightMetersPerSecond ||
        speedMetersPerSecond > engine::surfaceExplorer::maximumCruiseMetersPerSecond) {
        return std::unexpected("Cruise speed out of range [4, 120] m/s.");
    }
    cruiseMetersPerSecond_ = speedMetersPerSecond;
    return {};
}

SandboxWorldController::Result SandboxWorldController::adjustCruiseSpeed(double wheelNotches) {
    cruiseMetersPerSecond_ = engine::surfaceExplorer::adjustSurfaceFlightSpeed(cruiseMetersPerSecond_, wheelNotches);
    return {};
}

SandboxWorldController::Result SandboxWorldController::setFlashlightMode(render::world::SurfaceFlashlightMode mode) {
    flashlightMode_ = mode;
    return {};
}

SandboxWorldController::Result SandboxWorldController::cycleFlashlightMode() {
    flashlightMode_ = render::world::nextSurfaceFlashlightMode(flashlightMode_);
    return {};
}

SandboxWorldController::Result SandboxWorldController::setTemporalAntialiasingEnabled(bool enabled) {
    temporalAntialiasingEnabled_ = enabled;
    return {};
}

SandboxWorldController::Result SandboxWorldController::setClayGeometryMode(bool enabled) {
    clayGeometryMode_ = enabled;
    return {};
}

SandboxWorldController::Result SandboxWorldController::toggleClayGeometryMode() {
    clayGeometryMode_ = !clayGeometryMode_;
    return {};
}

SandboxWorldController::Result SandboxWorldController::setLiveTimePlaying(bool playing) {
    liveTimePlaying_ = playing;
    return {};
}

SandboxWorldController::Result SandboxWorldController::toggleLiveTime() {
    liveTimePlaying_ = !liveTimePlaying_;
    return {};
}

void SandboxWorldController::updateLocalSignedDistanceCollisionField(
    std::shared_ptr<const engine::surfaceExplorer::LocalSignedDistanceCollisionField> field) noexcept {
    const bool validGpuField = field != nullptr && field->isReady() && field->authoritativeGpuVolumetricField;
    if (surfaceCollision_ != nullptr) {
        surfaceCollision_->setLocalSignedDistanceField(std::move(field));
    }
    if (validGpuField && pendingInitialVolumetricSettle_ && !explorer_.flying) {
        pendingInitialVolumetricSettle_ = false;
        explorer_.grounded = false;
    }
}

} // namespace derivean::sandbox
