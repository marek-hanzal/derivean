#include "world/transition/fn/MoveSurfaceCameraAndReanchor.hpp"
#include "world/type/SimulationWorldState.hpp"

#include "camera/fn/CameraOperations.hpp"
#include "gpu/constant/GpuSurfaceDomainConstants.hpp"
#include "planet/inspection/fn/SampleContinuousPlanet.hpp"
#include "voxel/constant/VoxelConstants.hpp"
#include "voxel/fn/SurfaceAnchorFunctions.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::engine::world {

void moveSurfaceCameraAndReanchor(
    SimulationWorldState& worldState,
    float deltaEastMeters,
    float deltaNorthMeters,
    float deltaUpMeters
) {
    worldState.cameraState.surfacePositionMeters.x += deltaEastMeters;
    worldState.cameraState.surfacePositionMeters.z -= deltaNorthMeters;

    constexpr float reanchorThresholdMeters = 4.0f;
    if (std::abs(worldState.cameraState.surfacePositionMeters.x) >= reanchorThresholdMeters ||
        std::abs(worldState.cameraState.surfacePositionMeters.z) >= reanchorThresholdMeters) {
        const double stepMeters = voxel::voxelSizeMeters;
        const std::int32_t shiftEastSteps =
            static_cast<std::int32_t>(std::trunc(static_cast<double>(worldState.cameraState.surfacePositionMeters.x) / stepMeters));
        const std::int32_t shiftNorthSteps =
            static_cast<std::int32_t>(std::trunc(static_cast<double>(-worldState.cameraState.surfacePositionMeters.z) / stepMeters));

        if (shiftEastSteps != 0 || shiftNorthSteps != 0) {
            const double shiftEastMeters = static_cast<double>(shiftEastSteps) * stepMeters;
            const double shiftNorthMeters = static_cast<double>(shiftNorthSteps) * stepMeters;

            const double previousGrainEast = worldState.surfaceAnchor.grainOriginEastMeters;
            const double previousGrainNorth = worldState.surfaceAnchor.grainOriginNorthMeters;
            const auto previousAnchor = worldState.surfaceAnchor;
            worldState.surfaceAnchor = voxel::advanceSurfaceAnchorByLocalMeters(
                worldState.planetGrid,
                worldState.surfaceAnchor,
                shiftEastMeters,
                shiftNorthMeters
            );
            worldState.surfaceAnchor.grainOriginEastMeters = previousGrainEast + shiftEastMeters;
            worldState.surfaceAnchor.grainOriginNorthMeters = previousGrainNorth + shiftNorthMeters;
            worldState.surfaceAnchorGeneration += 1ULL;
            if (worldState.pendingCrosshairTeleport) {
                const auto reprojectedRay = camera::reprojectSurfaceCameraRay(
                    {worldState.pendingTeleportRayOriginMeters, worldState.pendingTeleportRayDirectionUnit},
                    previousAnchor,
                    worldState.surfaceAnchor
                );
                worldState.pendingTeleportRayOriginMeters = reprojectedRay.origin;
                worldState.pendingTeleportRayDirectionUnit = reprojectedRay.directionUnit;
                worldState.pendingTeleportAnchorGeneration = worldState.surfaceAnchorGeneration;
            }
            worldState.pendingGpuShiftEastMeters += shiftEastMeters;
            worldState.pendingGpuShiftNorthMeters += shiftNorthMeters;
            worldState.cameraState.surfacePositionMeters.x -= static_cast<float>(shiftEastMeters);
            worldState.cameraState.surfacePositionMeters.z += static_cast<float>(shiftNorthMeters);
            // Keep the local 32x32 D0 collision patch locked to world coordinates across the anchor shift.
            worldState.latestSurfaceProbeResult.patchCenterEastMeters -= static_cast<float>(shiftEastMeters);
            worldState.latestSurfaceProbeResult.patchCenterNorthMeters -= static_cast<float>(shiftNorthMeters);
        }
    }

    if (!worldState.cameraState.isWalkModeEnabled) {
        const auto& probe = worldState.latestSurfaceProbeResult;
        float groundElevation = probe.playerFootSurfaceHeightMeters;
        if (!std::isfinite(groundElevation)) {
            const auto anchorGroundSample = simulation::planet::samplePlanetContinuousAtDirection(
                worldState.planetGrid, worldState.planetConfiguration, worldState.currentPlanetState,
                worldState.surfaceAnchor.anchorDirection
            );
            groundElevation = static_cast<float>(anchorGroundSample.surfaceElevationOffsetMeters);
        }
        worldState.cameraState.surfacePositionMeters.y = std::clamp(
            worldState.cameraState.surfacePositionMeters.y + deltaUpMeters,
            groundElevation + worldState.cameraState.eyeHeightAboveSurfaceMeters + 0.18f,
            groundElevation + static_cast<float>(gpu::gpuSurfaceMaxFlyAltitudeMeters)
        );
    }
}

} // namespace derivean::engine::world
