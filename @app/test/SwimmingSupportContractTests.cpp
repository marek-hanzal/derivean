#include "device/service/GraphicsDevice.hpp"
#include "gpu/constant/GpuSurfaceDomainConstants.hpp"
#include "gpu/type/GpuSurfaceCellState.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"
#include "surface/fixture/SurfaceCellIndex.hpp"
#include "world/lifecycle/fn/SimulationWorldLifecycle.hpp"
#include "world/transition/fn/RequestSurfaceTransition.hpp"
#include "GpuContractTests.hpp"

#include "material/fn/MaterialCatalog.hpp"
#include "material/fn/PhaseEquilibrium.hpp"
#include "player/locomotion/fn/StepPlayerLocomotion.hpp"
#include "player/type/PlayerLocomotionCommand.hpp"

#include <SDL3/SDL_gpu.h>
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <vector>

namespace derivean::application::test {

bool verifySwimmingSupport323(const render::device::GraphicsDevice& graphicsDevice) {
    using namespace engine;
    constexpr float bedHeightMeters = -4.0f;
    constexpr float waterDepthMeters = 4.0f;
    constexpr float waterTemperatureKelvin = 290.0f;
    constexpr float measurementTolerance = 0.001f;
    constexpr double frameDeltaSeconds = 1.0 / 60.0;

    auto worldState = world::createInitialSimulationWorld(42ULL);
    world::switchActiveViewMode(worldState, camera::ViewMode::SurfaceVoxels);
    worldState.isSimulationPaused = true;
    worldState.cameraState.isWalkModeEnabled = true;
    render::simulation::GpuSimulationEngine simulationEngine;
    if (!simulationEngine.initialize(graphicsDevice, worldState)) {
        return false;
    }

    constexpr auto water = simulation::material::MaterialIdentifier::Water;
    gpu::GpuSurfaceCellState waterColumn{};
    waterColumn.fluidDepthMeters = waterDepthMeters;
    waterColumn.temperatureKelvin = waterTemperatureKelvin;
    waterColumn.solidFraction = 0.0f;
    waterColumn.depthTemperatureProduct = waterDepthMeters * static_cast<float>(
        simulation::material::computeSpecificEnthalpyEquivalentKelvin(waterTemperatureKelvin, water)
    );
    waterColumn.gpuMaterialIndex = static_cast<float>(simulation::material::computeGpuMaterialTableIndex(water));
    waterColumn.thermodynamicMaterialIndex = waterColumn.gpuMaterialIndex;

    const float eyeHeightMeters = worldState.cameraState.eyeHeightAboveSurfaceMeters;
    player::PlayerLocomotionCommand diveCommand{};
    diveCommand.ascendInput = -1.0f;
    std::vector<gpu::GpuSurfaceCellState> surface(gpu::gpuSurfaceTotalCellCount);
    float stationaryEyeHeightMeters = 0.0f;
    bool passed = true;
    for (const float depthRateMetersPerSecond : {0.0f, -4.0f, 4.0f}) {
        waterColumn.depthRateMetersPerSecond = depthRateMetersPerSecond;
        for (std::uint32_t domain = 0; domain < gpu::gpuSurfaceDomainCount; ++domain) {
            waterColumn.bedrockElevationMeters = gpu::gpuSurfaceDomainReferenceDepthMeters[domain] + bedHeightMeters;
            std::fill_n(surface.begin() + flatSurfaceIndex(domain, 0U, 0U), gpu::gpuSurfaceCellsPerDomain, waterColumn);
        }
        worldState.cameraState.surfacePositionMeters = {0.0f, bedHeightMeters + eyeHeightMeters, 0.0f};
        if (!simulationEngine.uploadSurfaceStatesBlocking(surface)) {
            return false;
        }
        SDL_GPUCommandBuffer* commands = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        if (commands == nullptr) {
            return false;
        }
        simulationEngine.beginFrameSubmission(commands, worldState);
        simulationEngine.dispatchFrameSimulation(
            commands, worldState, 0.0, {0.0f, 2.0f, 0.0f}, {0.0f, -1.0f, 0.0f}, false
        );
        SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commands);
        const bool submitted = fence != nullptr && SDL_WaitForGPUFences(graphicsDevice.deviceHandle(), true, &fence, 1U);
        simulationEngine.trackSubmittedFence(fence, false, &worldState);
        if (!submitted) {
            return false;
        }
        simulationEngine.pollCompletedReadbacks(worldState, true);

        const auto& probe = worldState.latestSurfaceProbeResult;
        constexpr auto centralColumn = gpu::kGpuSurfaceProbePatchDimension / 2U;
        const float measuredBedHeightMeters =
            probe.localSolidHeightPatch[centralColumn * gpu::kGpuSurfaceProbePatchDimension + centralColumn];
        if (!(probe.patchValidFlag >= 0.5f &&
              std::abs(measuredBedHeightMeters - bedHeightMeters) < measurementTolerance &&
              std::abs(probe.playerFootSurfaceHeightMeters) < measurementTolerance &&
              std::abs(probe.footMobileFluidDepthMeters - waterDepthMeters) < measurementTolerance &&
              std::abs(probe.footSurfaceRateMetersPerSecond - depthRateMetersPerSecond) < measurementTolerance)) {
            std::fprintf(stderr, "[test-gpu] FAILED (#323 fixture at %+.1f m/s): bed %.4f, surface %.4f, depth %.4f, rate %.4f\n",
                depthRateMetersPerSecond, measuredBedHeightMeters, probe.playerFootSurfaceHeightMeters,
                probe.footMobileFluidDepthMeters, probe.footSurfaceRateMetersPerSecond);
            return false;
        }

        worldState.playerLocomotion = {};
        worldState.playerLocomotion.isGrounded = true;
        player::stepPlayerLocomotion(worldState, diveCommand, frameDeltaSeconds);
        const float feetHeightMeters = worldState.cameraState.surfacePositionMeters.y - eyeHeightMeters;
        const bool bedPassed = std::abs(feetHeightMeters - bedHeightMeters) < measurementTolerance &&
            worldState.playerLocomotion.isGrounded && worldState.playerLocomotion.isIntentionallySubmerged &&
            std::abs(worldState.playerLocomotion.verticalVelocityMetersPerSecond) < measurementTolerance;
        std::printf("[test-gpu] #323 dive at %+.1f m/s: bed %.4f m, feet %.4f m, grounded %d (%s)\n",
            depthRateMetersPerSecond, measuredBedHeightMeters, feetHeightMeters, worldState.playerLocomotion.isGrounded,
            bedPassed ? "PASS" : "FAIL");
        passed = bedPassed && passed;

        constexpr float initialFeetAboveBedMeters = bedHeightMeters + 0.10f;
        worldState.cameraState.surfacePositionMeters.y = initialFeetAboveBedMeters + eyeHeightMeters;
        worldState.playerLocomotion = {};
        player::stepPlayerLocomotion(worldState, diveCommand, frameDeltaSeconds);
        const float unsupportedFeetHeightMeters = worldState.cameraState.surfacePositionMeters.y - eyeHeightMeters;
        const bool unsupportedDivePassed = unsupportedFeetHeightMeters > bedHeightMeters &&
            unsupportedFeetHeightMeters < initialFeetAboveBedMeters && !worldState.playerLocomotion.isGrounded;
        std::printf("[test-gpu] #323 dive above bed at %+.1f m/s: feet %.4f m, grounded %d (%s)\n",
            depthRateMetersPerSecond, unsupportedFeetHeightMeters, worldState.playerLocomotion.isGrounded,
            unsupportedDivePassed ? "PASS" : "FAIL");
        passed = unsupportedDivePassed && passed;

        worldState.cameraState.surfacePositionMeters.y = probe.playerFootSurfaceHeightMeters;
        worldState.playerLocomotion = {};
        player::stepPlayerLocomotion(worldState, {}, frameDeltaSeconds);
        const float eyeHeightAfterStepMeters = worldState.cameraState.surfacePositionMeters.y;
        if (depthRateMetersPerSecond == 0.0f) {
            stationaryEyeHeightMeters = eyeHeightAfterStepMeters;
        } else {
            // The configured 55 ms readback lead gives a +0.22 m rise over the stationary case at +4 m/s.
            const float expectedRiseMeters = depthRateMetersPerSecond > 0.0f ? 0.22f : 0.0f;
            const float riseMeters = eyeHeightAfterStepMeters - stationaryEyeHeightMeters;
            const bool predictionPassed = std::abs(riseMeters - expectedRiseMeters) < measurementTolerance;
            std::printf("[test-gpu] #323 free-surface clearance at %+.1f m/s: rise %.4f m (%s)\n",
                depthRateMetersPerSecond, riseMeters, predictionPassed ? "PASS" : "FAIL");
            passed = predictionPassed && passed;
        }
    }
    return passed;
}

} // namespace derivean::application::test
