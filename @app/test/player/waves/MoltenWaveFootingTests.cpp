#include "player/fixture/PlayerWaveScenarios.hpp"

#include "device/service/GraphicsDevice.hpp"
#include "gpu/type/GpuSurfaceCellState.hpp"

#include "camera/fn/CameraOperations.hpp"
#include "gpu/constant/GpuSurfaceDomainConstants.hpp"
#include "material/type/MaterialIdentifier.hpp"
#include "player/locomotion/fn/StepPlayerLocomotion.hpp"
#include "player/type/PlayerLocomotionCommand.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"

#include <SDL3/SDL_gpu.h>
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <numbers>
#include <vector>

namespace derivean::application::test::player_contract::waves {

// 3a. 20 s live Metal GPU active molten wave idle + walking (600 frames @ 30 Hz = 20.0 s)
//     with pipelined non-blocking probe readback: camera eye must NEVER clip beneath local wave surface.
bool verifyMoltenWaveFooting(const PlayerWaveFixture& fixture) {
    using namespace derivean::engine;

    auto& graphicsDevice = fixture.graphicsDevice;
    auto& waveWorld = fixture.world;
    auto& waveEngine = fixture.simulation;
    const float eyeHeightMeters = fixture.eyeHeightMeters;
    const float planetReferenceDepthMeters = fixture.planetReferenceDepthMeters;
    const float magmaMaterialSlot = fixture.magmaMaterialSlot;

    std::vector<gpu::GpuSurfaceCellState> waveStates;
    if (!waveEngine.downloadActiveSurfaceStates(waveStates)) {
        waveEngine.shutdown();
        return false;
    }
    for (std::uint32_t domainIndex = 0U; domainIndex < 4U; ++domainIndex) {
        const float spacingMeters = gpu::gpuSurfaceDomainSpacingMeters[domainIndex];
        const float halfSpanMeters = 256.0f * spacingMeters;
        const float referenceDepthMeters = gpu::gpuSurfaceDomainReferenceDepthMeters[domainIndex];
        const std::size_t domainBase = static_cast<std::size_t>(domainIndex) * 512U * 512U;
        for (std::uint32_t northCell = 0U; northCell < 512U; ++northCell) {
            const float northMeters = (static_cast<float>(northCell) + 0.5f) * spacingMeters - halfSpanMeters;
            for (std::uint32_t eastCell = 0U; eastCell < 512U; ++eastCell) {
                const float eastMeters = (static_cast<float>(eastCell) + 0.5f) * spacingMeters - halfSpanMeters;
                auto& cell = waveStates[domainBase + static_cast<std::size_t>(northCell) * 512U + eastCell];
                const float primaryWaveMeters =
                    1.85f * std::sin(eastMeters * 0.42f + northMeters * 0.17f) +
                    0.75f * std::cos(northMeters * 0.65f - eastMeters * 0.25f);
                const float fluidDepthMeters = std::max(0.5f, referenceDepthMeters + primaryWaveMeters);
                cell.fluidDepthMeters = fluidDepthMeters;
                cell.bedrockElevationMeters = 0.0f;
                cell.temperatureKelvin = 2250.0f;
                cell.depthTemperatureProduct = fluidDepthMeters * (2250.0f + 400000.0f / 1200.0f);
                cell.depthTemperatureProductLow = 0.0f;
                cell.solidFraction = 0.0f;
                cell.gpuMaterialIndex = magmaMaterialSlot;
                cell.thermodynamicMaterialIndex = magmaMaterialSlot;
                cell.thermalColumnDepthMeters = planetReferenceDepthMeters;
                cell.momentumEastMetersSquaredPerSecond = -4.2f * fluidDepthMeters;
                cell.momentumNorthMetersSquaredPerSecond = -1.6f * fluidDepthMeters;
            }
        }
    }
    if (!waveEngine.uploadSurfaceStatesBlocking(waveStates)) {
        waveEngine.shutdown();
        return false;
    }

    waveWorld.cameraState.isWalkModeEnabled = true;
    waveWorld.cameraState.surfaceYawRadians = 0.35f;
    waveWorld.cameraState.surfacePitchRadians = -0.15f;
    waveWorld.cameraState.surfacePositionMeters = glm::vec3{0.0f, 2.5f + eyeHeightMeters, 0.0f};
    waveWorld.playerLocomotion.verticalVelocityMetersPerSecond = 0.0f;
    waveWorld.playerLocomotion.isGrounded = false;
    dispatchBlockingWaveProbe(fixture, 0.0);
    waveWorld.cameraState.surfacePositionMeters.y =
        waveWorld.latestSurfaceProbeResult.playerFootSurfaceHeightMeters + eyeHeightMeters;

    constexpr int kTotalWaveFrames = 600;
    constexpr double kWaveStepDeltaSeconds = 1.0 / 30.0;
    constexpr float kNearPlaneClearanceMeters = 0.08f;
    float minimumEyeClearanceMeters = 1.0e9f;
    float minimumObservedSurfaceMeters = 1.0e9f;
    float maximumObservedSurfaceMeters = -1.0e9f;
    double totalCpuLocomotionMicroseconds = 0.0;
    const auto waveLoopStartTime = std::chrono::steady_clock::now();

    for (int frameIndex = 0; frameIndex < kTotalWaveFrames; ++frameIndex) {
        waveEngine.pollCompletedReadbacks(waveWorld, false);
        const float currentSurfaceMeters = waveWorld.latestSurfaceProbeResult.playerFootSurfaceHeightMeters;
        minimumObservedSurfaceMeters = std::min(minimumObservedSurfaceMeters, currentSurfaceMeters);
        maximumObservedSurfaceMeters = std::max(maximumObservedSurfaceMeters, currentSurfaceMeters);

        player::PlayerLocomotionCommand waveCommand{};
        if (frameIndex >= 300) {
            waveCommand.forwardInput = 1.0f;
            waveCommand.sprintHeld = true;
        }
        const auto locomotionStartTime = std::chrono::steady_clock::now();
        player::stepPlayerLocomotion(waveWorld, waveCommand, kWaveStepDeltaSeconds);
        totalCpuLocomotionMicroseconds +=
            std::chrono::duration<double, std::micro>(std::chrono::steady_clock::now() - locomotionStartTime).count();

        const float eyeClearanceMeters =
            waveWorld.cameraState.surfacePositionMeters.y -
            waveWorld.latestSurfaceProbeResult.playerFootSurfaceHeightMeters;
        minimumEyeClearanceMeters = std::min(minimumEyeClearanceMeters, eyeClearanceMeters);

        const auto frameRay = camera::computeCameraRayFromNormalizedScreen(
            waveWorld.cameraState, camera::ViewMode::SurfaceVoxels, 16.0f / 10.0f, 0.5f, 0.5f
        );
        SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        waveEngine.dispatchFrameSimulation(
            commandBuffer, waveWorld, kWaveStepDeltaSeconds, frameRay.origin, frameRay.directionUnit, false
        );
        SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
        waveEngine.trackSubmittedFence(fence, false);
    }
    waveEngine.pollCompletedReadbacks(waveWorld, true);
    const double waveLoopTotalMilliseconds =
        std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - waveLoopStartTime).count();
    const double averageFrameMilliseconds = waveLoopTotalMilliseconds / static_cast<double>(kTotalWaveFrames);
    const double averageCpuLocomotionMicroseconds =
        totalCpuLocomotionMicroseconds / static_cast<double>(kTotalWaveFrames);
    const float finalEyeClearanceMeters =
        waveWorld.cameraState.surfacePositionMeters.y -
        waveWorld.latestSurfaceProbeResult.playerFootSurfaceHeightMeters;
    const float observedWaveRangeMeters = maximumObservedSurfaceMeters - minimumObservedSurfaceMeters;

    if (minimumEyeClearanceMeters < kNearPlaneClearanceMeters ||
        finalEyeClearanceMeters < kNearPlaneClearanceMeters ||
        observedWaveRangeMeters < 0.20f) {
        const auto& finalProbe = waveWorld.latestSurfaceProbeResult;
        std::fprintf(
            stderr,
            "[test-gpu] FAILED (#127 20s molten wave walk): minEyeClear=%.3f m finalEyeClear=%.3f m waveRange=%.3f m | cam=(%.2f,%.2f,%.2f) footH=%.2f centerH=%.2f solid=%.2f mobDepth=%.2f dhdt=%.2f mat=%.0f temp=%.1f vy=%.2f grounded=%d patchValid=%.0f\n",
            minimumEyeClearanceMeters, finalEyeClearanceMeters, observedWaveRangeMeters,
            waveWorld.cameraState.surfacePositionMeters.x,
            waveWorld.cameraState.surfacePositionMeters.y,
            waveWorld.cameraState.surfacePositionMeters.z,
            finalProbe.playerFootSurfaceHeightMeters,
            finalProbe.footCenterSurfaceHeightMeters,
            finalProbe.footSolidFraction,
            finalProbe.footMobileFluidDepthMeters,
            finalProbe.footSurfaceRateMetersPerSecond,
            finalProbe.footGpuMaterialIndex,
            finalProbe.footTemperatureKelvin,
            waveWorld.playerLocomotion.verticalVelocityMetersPerSecond,
            waveWorld.playerLocomotion.isGrounded ? 1 : 0,
            finalProbe.patchValidFlag
        );
        waveEngine.shutdown();
        return false;
    }
    std::printf(
        "[test-gpu] #127 20s molten wave walk/idle (600 frames @ 30Hz): minEyeClear=%.3f m finalEyeClear=%.3f m waveRange=%.2f m | avgFrame=%.3f ms cpuLoco=%.2f us\n",
        minimumEyeClearanceMeters, finalEyeClearanceMeters, observedWaveRangeMeters,
        averageFrameMilliseconds, averageCpuLocomotionMicroseconds
    );
    return true;
}

} // namespace derivean::application::test::player_contract::waves
