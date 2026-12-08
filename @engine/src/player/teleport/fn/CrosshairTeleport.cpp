#include "player/teleport/fn/CrosshairTeleport.hpp"
#include "world/type/SimulationWorldState.hpp"
#include "camera/type/CameraRay.hpp"

#include "camera/fn/CameraOperations.hpp"
#include "gpu/constant/GpuSurfaceDomainConstants.hpp"
#include "voxel/fn/SurfaceAnchorFunctions.hpp"
#include "world/transition/fn/RequestSurfaceTransition.hpp"
#include "world/transition/fn/MoveSurfaceCameraAndReanchor.hpp"
#include "gpu/type/GpuSurfaceProbeResult.hpp"

#include <cmath>
#include <glm/geometric.hpp>

namespace derivean::engine::player {

namespace {

bool doesProbeMatchTeleportRay(
    const gpu::GpuSurfaceProbeResult& probe,
    const glm::vec3& expectedOrigin,
    const glm::vec3& expectedDirection,
    std::uint64_t expectedAnchorGeneration
) noexcept {
    if (!probe.hasCrosshairRaySample) {
        return false; // Origin-foot-only vertical nadir GPU probe never matches a crosshair teleport ray (#112 P2).
    }
    if (!probe.hasRayMetadata) {
        return true; // Synthetic CPU probe without GPU dispatch metadata.
    }
    const glm::vec3 probeOrigin{probe.probeRayOriginX, probe.probeRayOriginY, probe.probeRayOriginZ};
    const glm::vec3 probeDirection{probe.probeRayDirX, probe.probeRayDirY, probe.probeRayDirZ};
    // Strict exact-ray match (<0.08 deg, <=5 cm origin): at 1 km altitude a 4 deg stale ray misses by ~70 m (#110 Finding 2).
    return (probe.probeAnchorGeneration == expectedAnchorGeneration) &&
           (glm::dot(probeDirection, expectedDirection) >= 0.999999f) &&
           (glm::length(probeOrigin - expectedOrigin) <= 0.05f);
}

bool executeCrosshairTeleportFromProbe(world::SimulationWorldState& worldState) {
    const auto& probe = worldState.latestSurfaceProbeResult;
    worldState.pendingCrosshairTeleport = false;
    const double currentCameraHeightMeters = static_cast<double>(worldState.cameraState.surfacePositionMeters.y);
    const double probeOriginHeightMeters = probe.hasRayMetadata
        ? static_cast<double>(probe.probeRayOriginY)
        : currentCameraHeightMeters;
    if (!probe.hasCrosshairRaySample ||
        !gpu::isLocalSurfaceDomainsVisibleAtCameraHeight(currentCameraHeightMeters) ||
        !gpu::isLocalSurfaceDomainsVisibleAtCameraHeight(probeOriginHeightMeters) ||
        probe.hitFoundFlag < 0.5f) {
        return false;
    }

    const auto& playerPositionMeters = worldState.cameraState.surfacePositionMeters;
    const float targetEastMeters = probe.hitEastMeters;
    const float targetNorthMeters = probe.hitNorthMeters;
    const float deltaEastMeters = targetEastMeters - playerPositionMeters.x;
    const float deltaNorthMeters = targetNorthMeters + playerPositionMeters.z;
    // Preserve the player's locomotion state when clicking almost straight down at their feet.
    constexpr float minimumHorizontalTeleportDistanceMeters = 0.25f;
    if (std::hypot(deltaEastMeters, deltaNorthMeters) < minimumHorizontalTeleportDistanceMeters) {
        return false;
    }

    const float safeLandingFeetHeightMeters = probe.hitSurfaceHeightMeters + 0.15f;
    worldState.playerLocomotion.verticalVelocityMetersPerSecond = 0.0f;
    worldState.playerLocomotion.isGrounded = true;
    worldState.playerLocomotion.isIntentionallySubmerged = false;

    if (std::hypot(targetEastMeters, targetNorthMeters) <= 12000.0f) {
        world::moveSurfaceCameraAndReanchor(worldState, deltaEastMeters, deltaNorthMeters, 0.0f);
        worldState.cameraState.surfacePositionMeters.y =
            safeLandingFeetHeightMeters + worldState.cameraState.eyeHeightAboveSurfaceMeters;
    } else {
        const auto targetAnchor = voxel::advanceSurfaceAnchorByLocalMeters(
            worldState.planetGrid,
            worldState.surfaceAnchor,
            static_cast<double>(targetEastMeters),
            static_cast<double>(targetNorthMeters)
        );
        world::landAtPlanetDirection(worldState, targetAnchor.anchorDirection);
    }
    return true;
}

} // namespace

bool teleportPlayerToCrosshairTarget(world::SimulationWorldState& worldState) {
    const double cameraHeightMeters = static_cast<double>(worldState.cameraState.surfacePositionMeters.y);
    if (worldState.activeViewMode != camera::ViewMode::SurfaceVoxels ||
        !gpu::isLocalSurfaceDomainsVisibleAtCameraHeight(cameraHeightMeters)) {
        worldState.pendingCrosshairTeleport = false;
        return false;
    }
    const auto& probe = worldState.latestSurfaceProbeResult;
    const glm::vec3 currentOrigin = worldState.cameraState.surfacePositionMeters;
    const glm::vec3 currentDirection = camera::computeSurfaceForwardDirection(worldState.cameraState);

    if (worldState.pendingCrosshairTeleport &&
        worldState.pendingTeleportAnchorGeneration == worldState.surfaceAnchorGeneration &&
        doesProbeMatchTeleportRay(
            probe,
            worldState.pendingTeleportRayOriginMeters,
            worldState.pendingTeleportRayDirectionUnit,
            worldState.pendingTeleportAnchorGeneration
        )) {
        return executeCrosshairTeleportFromProbe(worldState);
    }

    if (doesProbeMatchTeleportRay(probe, currentOrigin, currentDirection, worldState.surfaceAnchorGeneration)) {
        return executeCrosshairTeleportFromProbe(worldState);
    }

    // Store the exact clicked ray so resolveSurfaceProbeRayForFrame dispatches it on the very next GPU frame (#110).
    worldState.pendingCrosshairTeleport = true;
    worldState.pendingTeleportRayOriginMeters = currentOrigin;
    worldState.pendingTeleportRayDirectionUnit = currentDirection;
    worldState.pendingTeleportAnchorGeneration = worldState.surfaceAnchorGeneration;
    return false;
}

bool completePendingCrosshairTeleport(world::SimulationWorldState& worldState) {
    if (!worldState.pendingCrosshairTeleport) {
        return false;
    }
    const double currentCameraHeightMeters = static_cast<double>(worldState.cameraState.surfacePositionMeters.y);
    const double pendingOriginHeightMeters = static_cast<double>(worldState.pendingTeleportRayOriginMeters.y);
    if (worldState.activeViewMode != camera::ViewMode::SurfaceVoxels ||
        worldState.pendingTeleportAnchorGeneration != worldState.surfaceAnchorGeneration ||
        !gpu::isLocalSurfaceDomainsVisibleAtCameraHeight(currentCameraHeightMeters) ||
        !gpu::isLocalSurfaceDomainsVisibleAtCameraHeight(pendingOriginHeightMeters)) {
        worldState.pendingCrosshairTeleport = false;
        return false;
    }
    if (!doesProbeMatchTeleportRay(
            worldState.latestSurfaceProbeResult,
            worldState.pendingTeleportRayOriginMeters,
            worldState.pendingTeleportRayDirectionUnit,
            worldState.pendingTeleportAnchorGeneration
        )) {
        return false;
    }
    return executeCrosshairTeleportFromProbe(worldState);
}

camera::CameraRay resolveSurfaceProbeRayForFrame(
    const world::SimulationWorldState& worldState,
    float viewportAspectRatio
) noexcept {
    if (worldState.activeViewMode == camera::ViewMode::SurfaceVoxels &&
        worldState.pendingCrosshairTeleport &&
        worldState.pendingTeleportAnchorGeneration == worldState.surfaceAnchorGeneration) {
        return camera::CameraRay{
            worldState.pendingTeleportRayOriginMeters,
            worldState.pendingTeleportRayDirectionUnit,
        };
    }
    return camera::computeCameraRayFromNormalizedScreen(
        worldState.cameraState,
        camera::ViewMode::SurfaceVoxels,
        viewportAspectRatio,
        0.5f,
        0.5f
    );
}

} // namespace derivean::engine::player
