#include "player/fixture/SolidPlayerFixture.hpp"

#include "camera/fn/CameraOperations.hpp"
#include "device/service/GraphicsDevice.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"
#include "world/type/SimulationWorldState.hpp"

namespace derivean::application::test::player_contract {

void setFlatSolidDomainZero(
    const SolidPlayerFixture& fixture, float (*bedrockElevationAt)(float eastMeters, float northMeters)
) {
    const float planetReferenceDepthMeters =
        static_cast<float>(fixture.world.planetConfiguration.referenceFluidDepthMeters);
    for (std::uint32_t northIndex = 0U; northIndex < 512U; ++northIndex) {
        const float northMeters = (static_cast<float>(northIndex) + 0.5f - 256.0f) * 0.125f;
        for (std::uint32_t eastIndex = 0U; eastIndex < 512U; ++eastIndex) {
            const float eastMeters = (static_cast<float>(eastIndex) + 0.5f - 256.0f) * 0.125f;
            auto& cell = fixture.solidStates[static_cast<std::size_t>(northIndex) * 512U + eastIndex];
            cell.fluidDepthMeters = 4.0f;
            cell.thermalColumnDepthMeters = planetReferenceDepthMeters;
            cell.solidFraction = 1.0f;
            cell.bedrockElevationMeters = bedrockElevationAt(eastMeters, northMeters);
            cell.momentumEastMetersSquaredPerSecond = 0.0f;
            cell.momentumNorthMetersSquaredPerSecond = 0.0f;
        }
    }
    fixture.simulation.uploadSurfaceStatesBlocking(fixture.solidStates);
}

void dispatchBlockingSolidProbe(const SolidPlayerFixture& fixture) {
    const auto ray = engine::camera::computeCameraRayFromNormalizedScreen(
        fixture.world.cameraState, engine::camera::ViewMode::SurfaceVoxels, 16.0f / 10.0f, 0.5f, 0.5f
    );
    dispatchBlockingSolidProbe(fixture, ray.origin, ray.directionUnit);
}

void dispatchBlockingSolidProbe(
    const SolidPlayerFixture& fixture, const glm::vec3& origin, const glm::vec3& direction
) {
    SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(fixture.graphicsDevice.deviceHandle());
    fixture.simulation.dispatchFrameSimulation(commandBuffer, fixture.world, 0.0, origin, direction, false);
    SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
    fixture.simulation.trackSubmittedFence(fence, false);
    fixture.simulation.pollCompletedReadbacks(fixture.world, true);
}

} // namespace derivean::application::test::player_contract
