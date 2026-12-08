#include "FineCollisionPatchTests.hpp"

#include "device/service/GraphicsDevice.hpp"
#include "gpu/constant/GpuSurfaceDomainConstants.hpp"
#include "gpu/type/GpuSurfaceCellState.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"
#include "surface/fixture/SurfaceCellIndex.hpp"
#include "world/lifecycle/fn/SimulationWorldLifecycle.hpp"
#include "world/transition/fn/RequestSurfaceTransition.hpp"
#include "player/locomotion/constant/PlayerLocomotionConstants.hpp"
#include "player/locomotion/fn/StepPlayerLocomotion.hpp"
#include "player/type/PlayerLocomotionCommand.hpp"

#include <SDL3/SDL_gpu.h>
#include <array>
#include <cmath>
#include <cstdio>
#include <vector>

namespace derivean::application::test {

bool verifyFineCollisionPatchAlignment(const render::device::GraphicsDevice& graphicsDevice) {
    using namespace engine;
    auto worldState = world::createInitialSimulationWorld(42ULL);
    world::switchActiveViewMode(worldState, camera::ViewMode::SurfaceVoxels);
    worldState.cameraState.isWalkModeEnabled = true;
    worldState.cameraState.surfaceYawRadians = 0.0f;
    worldState.isSimulationPaused = true;

    render::simulation::GpuSimulationEngine simulationEngine;
    std::vector<gpu::GpuSurfaceCellState> surface;
    if (!simulationEngine.initialize(graphicsDevice, worldState) ||
        !simulationEngine.downloadActiveSurfaceStates(surface)) {
        return false;
    }
    gpu::GpuSurfaceCellState groundColumn{};
    groundColumn.fluidDepthMeters = gpu::gpuSurfaceDomainReferenceDepthMeters[0U];
    groundColumn.temperatureKelvin = 300.0f;
    groundColumn.depthTemperatureProduct = groundColumn.fluidDepthMeters * groundColumn.temperatureKelvin;
    groundColumn.solidFraction = 1.0f;
    auto wallColumn = groundColumn;
    wallColumn.bedrockElevationMeters = 4.0f;
    constexpr std::uint32_t wallColumnIndex = gpu::gpuSurfaceDomainDimension / 2U;
    for (std::uint32_t northColumn = 0; northColumn < gpu::gpuSurfaceDomainDimension; ++northColumn) {
        for (std::uint32_t eastColumn = 0; eastColumn < gpu::gpuSurfaceDomainDimension; ++eastColumn) {
            surface[flatSurfaceIndex(0U, eastColumn, northColumn)] =
                eastColumn >= wallColumnIndex || northColumn >= wallColumnIndex ? wallColumn : groundColumn;
        }
    }
    if (!simulationEngine.uploadSurfaceStatesBlocking(surface)) {
        return false;
    }

    const auto refreshProbe = [&](float eastMeters, float northMeters) {
        worldState.cameraState.surfacePositionMeters = {eastMeters, worldState.cameraState.eyeHeightAboveSurfaceMeters, -northMeters};
        SDL_GPUCommandBuffer* commands = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        if (commands == nullptr) {
            return false;
        }
        if (!simulationEngine.beginFrameSubmission(commands, worldState)) {
            SDL_CancelGPUCommandBuffer(commands);
            simulationEngine.trackSubmittedFence(nullptr, false, &worldState);
            return false;
        }
        simulationEngine.dispatchFrameSimulation(
            commands, worldState, 0.0, worldState.cameraState.surfacePositionMeters, {0.0f, -1.0f, 0.0f}, false
        );
        SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commands);
        simulationEngine.trackSubmittedFence(fence, false, &worldState);
        if (fence == nullptr) {
            return false;
        }
        simulationEngine.pollCompletedReadbacks(worldState, true);
        const auto& probe = worldState.latestSurfaceProbeResult;
        return probe.patchValidFlag > 0.5f &&
            std::abs(probe.patchCenterEastMeters - eastMeters) < 1.0e-6f &&
            std::abs(probe.patchCenterNorthMeters - northMeters) < 1.0e-6f;
    };

    constexpr float startingClearanceMeters = 0.375f;
    constexpr float requestedTravelMeters = 0.16f;
    constexpr double frameDeltaSeconds = static_cast<double>(requestedTravelMeters) / player::kPlayerWalkSpeedMetersPerSecond;
    constexpr float positionToleranceMeters = 0.002f;
    constexpr std::array<float, 3U> cameraOffsetsMeters{-0.035f, 0.0f, 0.035f};
    constexpr float fractionalEastShiftMeters = 0.040f;
    constexpr float fractionalNorthShiftMeters = -0.030f;
    bool passed = true;
    for (const bool useFractionalGridShift : {false, true}) {
        const float expectedEastRemainderMeters = useFractionalGridShift ? fractionalEastShiftMeters : 0.0f;
        const float expectedNorthRemainderMeters = useFractionalGridShift ? fractionalNorthShiftMeters : 0.0f;
        if (useFractionalGridShift) {
            worldState.pendingGpuShiftEastMeters = expectedEastRemainderMeters;
            worldState.pendingGpuShiftNorthMeters = expectedNorthRemainderMeters;
        }
        for (const bool diagonal : {false, true}) {
            for (float cameraOffsetMeters : cameraOffsetsMeters) {
                const float startEastMeters = -expectedEastRemainderMeters - startingClearanceMeters;
                const float startNorthMeters = -expectedNorthRemainderMeters - (diagonal ? startingClearanceMeters : 0.75f);
                if (!refreshProbe(startEastMeters + cameraOffsetMeters, startNorthMeters + cameraOffsetMeters)) {
                    return false;
                }
                worldState.cameraState.surfacePositionMeters = {
                    startEastMeters, worldState.cameraState.eyeHeightAboveSurfaceMeters, -startNorthMeters,
                };
                worldState.playerLocomotion = {};
                worldState.playerLocomotion.isGrounded = true;
                player::PlayerLocomotionCommand command{};
                command.rightInput = 1.0f;
                command.forwardInput = diagonal ? 1.0f : 0.0f;
                player::stepPlayerLocomotion(worldState, command, frameDeltaSeconds);

                // Four 4 cm sweep increments are attempted. From 37.5 cm away, only the first fits
                // before the 32 cm capsule reaches either wall. Diagonal motion projects the increment on both axes.
                const float expectedAxisTravelMeters = (requestedTravelMeters / 4.0f) *
                    (diagonal ? std::sqrt(0.5f) : 1.0f);
                const float endEastMeters = worldState.cameraState.surfacePositionMeters.x;
                const float endNorthMeters = -worldState.cameraState.surfacePositionMeters.z;
                const bool valid = std::abs(simulationEngine.domainShiftRemainderEastMeters().x - expectedEastRemainderMeters) < 1.0e-6f &&
                    std::abs(simulationEngine.domainShiftRemainderNorthMeters().x - expectedNorthRemainderMeters) < 1.0e-6f &&
                    std::abs(endEastMeters - (startEastMeters + expectedAxisTravelMeters)) < positionToleranceMeters &&
                    std::abs(endNorthMeters - (startNorthMeters + (diagonal ? expectedAxisTravelMeters : 0.0f))) < positionToleranceMeters;
                passed &= valid;
                std::printf("[test-gpu] #202 fine patch wall: gridShift=%d diagonal=%d camera offset=%.3f m end=(%.4f, %.4f) (%s)\n",
                            useFractionalGridShift, diagonal, cameraOffsetMeters, endEastMeters, endNorthMeters,
                            valid ? "PASS" : "FAIL");
            }
        }
    }
    return passed;
}

} // namespace derivean::application::test
