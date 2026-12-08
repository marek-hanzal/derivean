#include "player/fixture/PlayerWaveFixture.hpp"

#include "camera/fn/CameraOperations.hpp"
#include "device/service/GraphicsDevice.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"
#include "world/type/SimulationWorldState.hpp"

namespace derivean::application::test::player_contract {

void dispatchBlockingWaveProbe(const PlayerWaveFixture& fixture, double simulationDeltaSeconds) {
    using namespace derivean::engine;

    const auto cameraRay = camera::computeCameraRayFromNormalizedScreen(
        fixture.world.cameraState, camera::ViewMode::SurfaceVoxels, 16.0f / 10.0f, 0.5f, 0.5f
    );
    SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(fixture.graphicsDevice.deviceHandle());
    fixture.simulation.dispatchFrameSimulation(
        commandBuffer, fixture.world, simulationDeltaSeconds, cameraRay.origin, cameraRay.directionUnit, false
    );
    SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
    fixture.simulation.trackSubmittedFence(fence, false);
    fixture.simulation.pollCompletedReadbacks(fixture.world, true);
}

} // namespace derivean::application::test::player_contract
