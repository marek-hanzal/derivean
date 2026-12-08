#include "frame/presentation/fn/PrepareWorldPresentation.hpp"


#include "astronomy/fn/PlanetaryAstronomy.hpp"
#include "camera/fn/CameraOperations.hpp"
#include "world/time/fn/WorldSimulationClock.hpp"
#include "world/type/SimulationWorldState.hpp"


namespace derivean::application::frame {

WorldPresentation prepareWorldPresentation(
    const engine::world::SimulationWorldState& worldState,
    float swapchainAspect
) {
    const glm::mat4 projectionMatrix = engine::camera::computeReversedZProjectionMatrix(
        worldState.cameraState.verticalFieldOfViewRadians,
        swapchainAspect,
        0.08f,
        100.0f
    );
    const glm::mat4 viewMatrix =
        engine::camera::computeCameraViewMatrix(worldState.cameraState);
    const glm::vec3 cameraPosition =
        engine::camera::computeActiveCameraPosition(worldState.cameraState);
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
    const glm::mat4 viewProjection = projectionMatrix * viewMatrix;
    return {viewProjection, cameraPosition, shadingDirection};
}

} // namespace derivean::application::frame
