#include "player/locomotion/constant/PlayerLocomotionConstants.hpp"
#include "player/locomotion/fn/StepPlayerLocomotion.hpp"
#include "world/type/SimulationWorldState.hpp"
#include "player/type/PlayerLocomotionCommand.hpp"

#include "camera/fn/CameraOperations.hpp"
#include "planet/inspection/fn/SampleContinuousPlanet.hpp"
#include "player/locomotion/fn/StepPlayerFlight.hpp"
#include "player/locomotion/fn/StepPlayerOnFoot.hpp"

#include <algorithm>
#include <cmath>
#include <glm/geometric.hpp>

namespace derivean::engine::player {

namespace {

// Extrapolate only rising waves through the measured readback latency, capped at two metres.
constexpr float kProbeReadbackLatencySeconds = 0.055f;
constexpr float kMaximumWaveRiseLeadMeters = 2.0f;

float computeWaveRiseLatencyLeadMeters(const gpu::GpuSurfaceProbeResult& probe) noexcept {
    if (!std::isfinite(probe.footSurfaceRateMetersPerSecond) ||
        probe.footSurfaceRateMetersPerSecond <= 0.0f) {
        return 0.0f;
    }
    return std::clamp(
        probe.footSurfaceRateMetersPerSecond * kProbeReadbackLatencySeconds,
        0.0f,
        kMaximumWaveRiseLeadMeters
    );
}

float resolveLocalGroundHeightMeters(const world::SimulationWorldState& worldState) noexcept {
    const auto& probe = worldState.latestSurfaceProbeResult;
    const float probeFootHeightMeters = probe.playerFootSurfaceHeightMeters;
    if (std::isfinite(probeFootHeightMeters)) {
        return probeFootHeightMeters;
    }
    const auto sample = simulation::planet::samplePlanetContinuousAtDirection(
        worldState.planetGrid,
        worldState.planetConfiguration,
        worldState.currentPlanetState,
        worldState.surfaceAnchor.anchorDirection
    );
    return static_cast<float>(sample.surfaceElevationOffsetMeters);
}

} // namespace

void stepPlayerLocomotion(
    world::SimulationWorldState& worldState,
    const PlayerLocomotionCommand& command,
    double frameDeltaSeconds
) {
    if (worldState.activeViewMode != camera::ViewMode::SurfaceVoxels) {
        return;
    }
    const bool awaitingSurfaceResetProbe =
        worldState.requiresGpuSurfaceReset &&
        worldState.latestSurfaceProbeResult.probeAnchorGeneration != 0ULL &&
        worldState.latestSurfaceProbeResult.probeAnchorGeneration != worldState.surfaceAnchorGeneration;
    if (awaitingSurfaceResetProbe) {
        worldState.playerLocomotion.verticalVelocityMetersPerSecond = 0.0f;
        worldState.playerLocomotion.isGrounded = false;
        return;
    }

    const float stepDeltaSeconds = static_cast<float>(std::clamp(frameDeltaSeconds, 0.0005, 0.05));
    auto& cameraState = worldState.cameraState;
    auto& locomotionState = worldState.playerLocomotion;
    const auto& probe = worldState.latestSurfaceProbeResult;

    // Smooth telescope zoom (Z hold: 16 deg vs 62 deg default).
    const float targetFieldOfViewRadians = command.zoomHeld ? kPlayerZoomFovRadians : kPlayerDefaultFovRadians;
    const float fieldOfViewBlend = std::min(1.0f, stepDeltaSeconds * 14.0f);
    locomotionState.currentFieldOfViewRadians += (targetFieldOfViewRadians - locomotionState.currentFieldOfViewRadians) * fieldOfViewBlend;
    cameraState.verticalFieldOfViewRadians = locomotionState.currentFieldOfViewRadians;

    const glm::vec3 forwardDirection = camera::computeSurfaceForwardDirection(cameraState);
    const glm::vec3 horizontalForwardDirection = glm::normalize(glm::vec3{forwardDirection.x, 0.0f, forwardDirection.z});
    const glm::vec3 rightDirection = glm::normalize(glm::cross(horizontalForwardDirection, glm::vec3{0.0f, 1.0f, 0.0f}));

    const float eyeHeightMeters = cameraState.eyeHeightAboveSurfaceMeters;
    const float groundHeightMeters = resolveLocalGroundHeightMeters(worldState);
    const float startEastMeters = cameraState.surfacePositionMeters.x;
    const float startNorthMeters = -cameraState.surfacePositionMeters.z;
    const float feetHeightMeters = cameraState.surfacePositionMeters.y - eyeHeightMeters;

    const auto previousEastAxis = worldState.surfaceAnchor.eastAxis;
    const auto previousNorthAxis = worldState.surfaceAnchor.northAxis;

    const float waveRiseLeadMeters = computeWaveRiseLatencyLeadMeters(probe);

    const PlayerMovementFrame frame{
        .stepDeltaSeconds = stepDeltaSeconds,
        .forwardDirection = forwardDirection,
        .horizontalForwardDirection = horizontalForwardDirection,
        .rightDirection = rightDirection,
        .eyeHeightMeters = eyeHeightMeters,
        .groundHeightMeters = groundHeightMeters,
        .startEastMeters = startEastMeters,
        .startNorthMeters = startNorthMeters,
        .feetHeightMeters = feetHeightMeters,
        .previousEastAxis = previousEastAxis,
        .previousNorthAxis = previousNorthAxis,
        .waveRiseLeadMeters = waveRiseLeadMeters,
    };
    if (cameraState.isWalkModeEnabled) {
        stepPlayerOnFoot(worldState, command, frame);
    } else {
        stepPlayerFlight(worldState, command, frame);
    }
}

} // namespace derivean::engine::player
