// Cohesive 1:1 original DeRivean Walk/Jump/Gravity/Collision, Fly, Z-zoom, and Shift+Click teleport controller (267 lines).
#include "player/fn/StepPlayerLocomotion.hpp"

#include "camera/fn/CameraOperations.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"
#include "planet/fn/InspectPlanetState.hpp"
#include "voxel/fn/SurfaceAnchorFunctions.hpp"
#include "world/fn/SimulationWorldFunctions.hpp"

#include <algorithm>
#include <cmath>
#include <glm/geometric.hpp>

namespace derivean::engine::player {

namespace {

float reprojectYawAfterAnchorTransport(
    float yawRadians,
    const simulation::math::Vector3Double& previousEast,
    const simulation::math::Vector3Double& previousNorth,
    const simulation::math::Vector3Double& nextEast,
    const simulation::math::Vector3Double& nextNorth
) noexcept {
    // Forward direction in local ENU for surfaceYawRadians: (+sin(yaw), 0, -cos(yaw)) in (E, U, S) -> (+sin(yaw) E, +cos(yaw) N).
    const double sinYaw = std::sin(static_cast<double>(yawRadians));
    const double cosYaw = std::cos(static_cast<double>(yawRadians));
    const auto worldForward = simulation::math::addVectors(
        simulation::math::scaleVector(previousEast, sinYaw),
        simulation::math::scaleVector(previousNorth, cosYaw)
    );
    const double nextE = simulation::math::computeDotProduct(worldForward, nextEast);
    const double nextN = simulation::math::computeDotProduct(worldForward, nextNorth);
    if (std::hypot(nextE, nextN) < 1.0e-5) {
        return yawRadians;
    }
    return static_cast<float>(std::atan2(nextE, nextN));
}

float resolveLocalGroundHeightMeters(const world::SimulationWorldState& worldState) noexcept {
    const auto& probe = worldState.latestSurfaceProbeResult;
    const float probeFootH = probe.playerFootSurfaceHeightMeters;
    // Before the first GPU probe arrives on a fresh world, fall back safely to the continuous planet sample.
    if (std::isfinite(probeFootH)) {
        return probeFootH;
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

    const float dt = static_cast<float>(std::clamp(frameDeltaSeconds, 0.0005, 0.05));
    auto& cam = worldState.cameraState;
    auto& loco = worldState.playerLocomotion;
    const auto& probe = worldState.latestSurfaceProbeResult;

    // Smooth telescope zoom (Z hold: 16 deg vs 62 deg default).
    const float targetFov = command.zoomHeld ? kPlayerZoomFovRadians : kPlayerDefaultFovRadians;
    const float fovBlend = std::min(1.0f, dt * 14.0f);
    loco.currentFieldOfViewRadians += (targetFov - loco.currentFieldOfViewRadians) * fovBlend;
    cam.verticalFieldOfViewRadians = loco.currentFieldOfViewRadians;

    const glm::vec3 lookDir = camera::computeSurfaceForwardDirection(cam);
    const glm::vec3 flatLook = glm::normalize(glm::vec3{lookDir.x, 0.0f, lookDir.z});
    const glm::vec3 rightDir = glm::normalize(glm::cross(flatLook, glm::vec3{0.0f, 1.0f, 0.0f}));

    const float eyeHeight = cam.eyeHeightAboveSurfaceMeters;
    const float groundY = resolveLocalGroundHeightMeters(worldState);
    float feetY = cam.surfacePositionMeters.y - eyeHeight;

    const auto previousEastAxis = worldState.surfaceAnchor.eastAxis;
    const auto previousNorthAxis = worldState.surfaceAnchor.northAxis;

    if (!cam.isWalkModeEnabled) {
        // Original DeRivean 3D flight: WASD along 3D look vector, Space ascend, Shift descend,
        // Ctrl altitude-scaled turbo boost (75 m/s near surface soaring smoothly into orbital space).
        loco.verticalVelocityMetersPerSecond = 0.0f;
        loco.isGrounded = false;

        glm::vec3 thrust{0.0f, command.ascendInput, 0.0f};
        thrust += lookDir * command.forwardInput;
        thrust += rightDir * command.rightInput;
        const float thrustLen = glm::length(thrust);

        const float altitudeAboveGround = std::max(0.0f, feetY - groundY);
        const float cruiseBase = std::max(kPlayerFlySpeedMetersPerSecond, cam.surfaceMoveSpeedMetersPerSecond);
        float speed = cruiseBase;
        if (command.boostHeld) {
            const float altitudeScale = 1.0f + altitudeAboveGround / 1000.0f;
            speed = std::max(
                kPlayerBoostFlySpeedMetersPerSecond * std::min(altitudeScale, 60.0f),
                altitudeAboveGround * 0.90f
            );
        } else if (altitudeAboveGround > 250.0f) {
            speed = std::max(cruiseBase, altitudeAboveGround * 0.45f);
        }

        const float flyPerimMax = std::max(
            std::max(probe.footEastSurfaceHeightMeters, probe.footWestSurfaceHeightMeters),
            std::max(probe.footNorthSurfaceHeightMeters, probe.footSouthSurfaceHeightMeters)
        );
        const float minimumFlyFeetY =
            (std::isfinite(flyPerimMax) ? std::max(groundY, flyPerimMax) : groundY) + 0.25f;
        const float perFrameCap =
            (altitudeAboveGround > 40000.0f) ? 250000.0f : ((altitudeAboveGround > 2000.0f) ? 3000.0f : 350.0f);
        if (thrustLen > 1.0e-4f) {
            const glm::vec3 normalizedThrust = thrust / std::max(1.0f, thrustLen);
            glm::vec3 displacement = normalizedThrust * std::min(speed * dt, perFrameCap);
            // Prevent flying underneath local ground ridges or hillsides.
            if (feetY + displacement.y < minimumFlyFeetY) {
                displacement.y = minimumFlyFeetY - feetY;
            }
            world::moveSurfaceCameraAndReanchor(worldState, displacement.x, -displacement.z, displacement.y);
            cam.surfaceYawRadians = reprojectYawAfterAnchorTransport(
                cam.surfaceYawRadians,
                previousEastAxis,
                previousNorthAxis,
                worldState.surfaceAnchor.eastAxis,
                worldState.surfaceAnchor.northAxis
            );
        } else if (feetY < minimumFlyFeetY) {
            cam.surfacePositionMeters.y = minimumFlyFeetY + eyeHeight;
        }
        return;
    }

    // Walk Mode: authoritative gravity, Space jumping, 0.28 m step-up & floor-stick,
    // 0.32 m capsule horizontal cliff collision/sliding, and liquid magma/water drag & drift (#110).
    const float gravity = static_cast<float>(worldState.planetConfiguration.surfaceGravityMetersPerSecondSquared);
    const bool onMobileLiquid = (probe.footSolidFraction < 0.60f);
    const float liquidDrag = onMobileLiquid ? 0.62f : 1.0f;

    float moveSpeed = command.sprintHeld ? kPlayerSprintSpeedMetersPerSecond : kPlayerWalkSpeedMetersPerSecond;
    if (command.boostHeld) {
        moveSpeed *= kPlayerFootBoostMultiplier;
    }
    moveSpeed *= liquidDrag;

    glm::vec3 wishHorizontal = flatLook * command.forwardInput + rightDir * command.rightInput;
    const float wishLen = glm::length(wishHorizontal);
    if (wishLen > 1.0f) {
        wishHorizontal /= wishLen;
    }
    float velEast = wishHorizontal.x * moveSpeed;
    float velNorth = -wishHorizontal.z * moveSpeed;

    // Couple real GPU liquid surface current drift when standing on molten magma / flowing water.
    if (onMobileLiquid && loco.isGrounded) {
        velEast += std::clamp(probe.footFlowVelocityEastMetersPerSecond * 0.55f, -3.5f, 3.5f);
        velNorth += std::clamp(probe.footFlowVelocityNorthMetersPerSecond * 0.55f, -3.5f, 3.5f);
    }

    // Capsule horizontal cliff collision against the 4 cardinal GPU footprint samples (+/- 0.32 m).
    // Allows stepping smoothly up slopes and <= 0.28 m voxel ledges while blocking vertical cliffs until jumped!
    const float maxClimbableY = feetY + kPlayerStepUpHeightMeters;
    if (velEast > 0.0f && probe.footEastSurfaceHeightMeters > maxClimbableY) {
        velEast = 0.0f;
    } else if (velEast < 0.0f && probe.footWestSurfaceHeightMeters > maxClimbableY) {
        velEast = 0.0f;
    }
    if (velNorth > 0.0f && probe.footNorthSurfaceHeightMeters > maxClimbableY) {
        velNorth = 0.0f;
    } else if (velNorth < 0.0f && probe.footSouthSurfaceHeightMeters > maxClimbableY) {
        velNorth = 0.0f;
    }

    const bool wasGrounded =
        loco.isGrounded || (feetY <= groundY + 0.08f && loco.verticalVelocityMetersPerSecond <= 0.15f);

    bool jumpedThisFrame = false;
    if (command.jumpPressed && wasGrounded) {
        loco.verticalVelocityMetersPerSecond =
            onMobileLiquid ? std::max(kPlayerSwimStrokeSpeedMetersPerSecond, kPlayerJumpSpeedMetersPerSecond * 0.85f)
                           : kPlayerJumpSpeedMetersPerSecond;
        loco.isGrounded = false;
        jumpedThisFrame = true;
    }

    float newFeetY = feetY;
    if (!jumpedThisFrame && wasGrounded && std::abs(groundY - feetY) <= kPlayerStickToFloorStepDownMeters) {
        // Stick smoothly to slopes and <= 0.28 m voxel steps (up or down) without bouncing.
        newFeetY = groundY;
        loco.verticalVelocityMetersPerSecond = 0.0f;
        loco.isGrounded = true;
    } else {
        // Real ballistic arc & falling off ledges under planetary gravity.
        loco.verticalVelocityMetersPerSecond =
            std::max(loco.verticalVelocityMetersPerSecond - gravity * dt, -65.0f);
        newFeetY = feetY + loco.verticalVelocityMetersPerSecond * dt;
        if (newFeetY <= groundY) {
            newFeetY = groundY;
            loco.verticalVelocityMetersPerSecond = 0.0f;
            loco.isGrounded = true;
        } else {
            loco.isGrounded = false;
        }
    }

    const float deltaEast = velEast * dt;
    const float deltaNorth = velNorth * dt;
    if (std::abs(deltaEast) > 0.0f || std::abs(deltaNorth) > 0.0f) {
        world::moveSurfaceCameraAndReanchor(worldState, deltaEast, deltaNorth, 0.0f);
        cam.surfaceYawRadians = reprojectYawAfterAnchorTransport(
            cam.surfaceYawRadians,
            previousEastAxis,
            previousNorthAxis,
            worldState.surfaceAnchor.eastAxis,
            worldState.surfaceAnchor.northAxis
        );
    }
    cam.surfacePositionMeters.y = newFeetY + eyeHeight;
}

bool teleportPlayerToCrosshairTarget(world::SimulationWorldState& worldState) {
    if (worldState.activeViewMode != camera::ViewMode::SurfaceVoxels) {
        return false;
    }
    const auto& probe = worldState.latestSurfaceProbeResult;
    if (probe.hitFoundFlag < 0.5f) {
        return false;
    }

    const float targetEast = probe.hitEastMeters;
    const float targetNorth = probe.hitNorthMeters;
    const float horizontalDistance = std::hypot(targetEast, targetNorth);
    if (horizontalDistance < 0.25f) {
        return false;
    }

    const float safeLandingFeetY = probe.hitSurfaceHeightMeters + 0.15f;
    worldState.playerLocomotion.verticalVelocityMetersPerSecond = 0.0f;
    worldState.playerLocomotion.isGrounded = true;

    if (horizontalDistance <= 12000.0f) {
        const float deltaEast = targetEast - worldState.cameraState.surfacePositionMeters.x;
        const float deltaNorth = targetNorth - (-worldState.cameraState.surfacePositionMeters.z);
        world::moveSurfaceCameraAndReanchor(worldState, deltaEast, deltaNorth, 0.0f);
        worldState.cameraState.surfacePositionMeters.y =
            safeLandingFeetY + worldState.cameraState.eyeHeightAboveSurfaceMeters;
    } else {
        const auto targetAnchor = voxel::advanceSurfaceAnchorByLocalMeters(
            worldState.planetGrid,
            worldState.surfaceAnchor,
            static_cast<double>(targetEast),
            static_cast<double>(targetNorth)
        );
        world::landAtPlanetDirection(worldState, targetAnchor.anchorDirection);
    }
    return true;
}

} // namespace derivean::engine::player
