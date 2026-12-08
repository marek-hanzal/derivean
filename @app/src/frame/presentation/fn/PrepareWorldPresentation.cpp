#include "frame/presentation/fn/PrepareWorldPresentation.hpp"


#include "astronomy/fn/PlanetaryAstronomy.hpp"
#include "camera/fn/CameraOperations.hpp"
#include "gpu/constant/GpuSurfaceDomainConstants.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"
#include "world/time/fn/WorldSimulationClock.hpp"
#include "world/type/SimulationWorldState.hpp"
#include "gpu/type/GpuSurfaceProbeResult.hpp"

#include <algorithm>
#include <cmath>
#include <glm/geometric.hpp>

namespace derivean::application::frame {

WorldPresentation prepareWorldPresentation(
    const engine::world::SimulationWorldState& worldState,
    const engine::gpu::GpuSurfaceProbeResult& activeProbe,
    float swapchainAspect
) {
    const float localGroundElevationMeters =
        (activeProbe.patchValidFlag > 0.5f && std::isfinite(activeProbe.playerFootSurfaceHeightMeters))
            ? activeProbe.playerFootSurfaceHeightMeters
            : ((worldState.latestSurfaceProbeResult.patchValidFlag > 0.5f &&
                std::isfinite(worldState.latestSurfaceProbeResult.playerFootSurfaceHeightMeters))
                   ? worldState.latestSurfaceProbeResult.playerFootSurfaceHeightMeters
                   : (worldState.cameraState.surfacePositionMeters.y -
                      worldState.cameraState.eyeHeightAboveSurfaceMeters));
    const float heightAboveGroundMeters =
        std::max(0.0f, worldState.cameraState.surfacePositionMeters.y - localGroundElevationMeters);
    // Scale Reversed-Z near clip plane strictly by height ABOVE local terrain (never elevation above
    // sea level), so standing on a +6 km Airy mountain keeps near = 0.08 m without slicing the ground.
    const float nearPlaneMeters =
        (worldState.activeViewMode == engine::camera::ViewMode::SurfaceVoxels)
            ? std::max(0.08f, std::max(0.0f, heightAboveGroundMeters - 200.0f) * 0.0005f)
            : 0.08f;
    const glm::mat4 projectionMatrix = engine::camera::computeReversedZProjectionMatrix(
        worldState.cameraState.verticalFieldOfViewRadians,
        swapchainAspect,
        nearPlaneMeters,
        static_cast<float>(engine::gpu::gpuSurfaceRenderFarPlaneMeters)
    );
    const glm::mat4 viewMatrix =
        engine::camera::computeCameraViewMatrix(worldState.cameraState, worldState.activeViewMode);
    const glm::vec3 cameraPosition =
        engine::camera::computeActiveCameraPosition(worldState.cameraState, worldState.activeViewMode);
    const auto astronomyState = derivean::simulation::astronomy::evaluatePlanetaryAstronomy(
        worldState.planetConfiguration.astronomyConfiguration,
        engine::world::readWorldSimulationClock(worldState)
    );
    const auto& sunDirection = astronomyState.sunDirectionUnit;
    glm::vec3 shadingDirection{
        static_cast<float>(sunDirection.coordinateX),
        static_cast<float>(sunDirection.coordinateY),
        static_cast<float>(sunDirection.coordinateZ),
    };
    if (worldState.activeViewMode != engine::camera::ViewMode::OrbitalGlobe) {
        const double localEast = derivean::simulation::math::computeDotProduct(sunDirection, worldState.surfaceAnchor.eastAxis);
        const double localUp = derivean::simulation::math::computeDotProduct(sunDirection, worldState.surfaceAnchor.upAxis);
        const double localNorth = derivean::simulation::math::computeDotProduct(sunDirection, worldState.surfaceAnchor.northAxis);
        shadingDirection = glm::normalize(glm::vec3{
            static_cast<float>(localEast),
            static_cast<float>(localUp),
            static_cast<float>(-localNorth),
        });
    }

    const glm::mat4 viewProjection = projectionMatrix * viewMatrix;
    return {viewProjection, cameraPosition, shadingDirection};
}

} // namespace derivean::application::frame
