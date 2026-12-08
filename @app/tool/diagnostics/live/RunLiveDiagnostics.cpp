#include "diagnostics/live/RunLiveDiagnostics.hpp"

#include "diagnostics/report/PrintLiveDiagnosticReport.hpp"
#include "planet/fn/InitializePlanetState.hpp"
#include "planet/diagnostics/fn/ComputePlanetDiagnostics.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"
#include "sphere/fn/BuildVoronoiSphereGrid.hpp"
#include "world/lifecycle/fn/SimulationWorldLifecycle.hpp"
#include "world/time/fn/WorldSimulationClock.hpp"
#include "world/type/SimulationWorldState.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>

namespace derivean::application::tool {

bool runLiveDiagnostics(
    const render::device::GraphicsDevice& graphicsDevice,
    const DiagnosticsOptions& options
) {
    const auto initializationStart = std::chrono::steady_clock::now();
    engine::world::SimulationWorldState worldState = engine::world::createInitialSimulationWorld(options.randomSeed);
    bool configurationMutated =
        std::abs(options.targetCellSpacingKilometers - worldState.planetConfiguration.targetCellSpacingKilometers) > 1.0e-6 ||
        options.lloydRelaxationIterations != worldState.planetConfiguration.lloydRelaxationIterations ||
        !options.toggleOverrides.empty();
    for (const PhysicsToggleOverride& toggleOverride : options.toggleOverrides) {
        applyNamedPhysicsToggle(
            worldState.planetConfiguration, toggleOverride.toggleName, toggleOverride.enabled
        );
    }
    if (configurationMutated) {
        worldState.planetConfiguration.targetCellSpacingKilometers = options.targetCellSpacingKilometers;
        worldState.planetConfiguration.lloydRelaxationIterations = options.lloydRelaxationIterations;
        worldState.planetGrid = simulation::sphere::buildVoronoiSphereGrid(
            worldState.planetConfiguration.targetCellSpacingKilometers,
            worldState.planetConfiguration.planetRadiusMeters,
            worldState.planetConfiguration.lloydRelaxationIterations
        );
        worldState.initialPlanetState = simulation::planet::initializePlanetState(
            worldState.planetGrid,
            worldState.planetConfiguration
        );
        worldState.currentPlanetState = worldState.initialPlanetState;
        worldState.latestPlanetDiagnostics = simulation::planet::computePlanetDiagnostics(
            worldState.planetGrid,
            worldState.planetConfiguration,
            worldState.initialPlanetState
        );
    }

    // Compute the explicit CFL-safe live substep ceiling from both the surface Domain 1 bound (0.024 s)
    // and the global planetary shallow-water wave speed so --step-seconds can never blow past CFL (#112).
    constexpr double kSurfaceDomainSafeLiveSubstepSeconds = 0.024;
    constexpr std::uint64_t kMaximumLiveSubstepBudget = 7200ULL;
    const double gravityWaveSpeedMetersPerSecond = std::sqrt(
        std::max(worldState.planetConfiguration.surfaceGravityMetersPerSecondSquared, 1.0e-3) *
        std::max(worldState.planetConfiguration.referenceFluidDepthMeters, 1.0e-3)
    );
    const double planetCflSafeStepSeconds =
        0.9 * worldState.planetConfiguration.maximumCourantNumber *
        std::max(worldState.planetGrid.minimumCellWidthMeters, 1.0) /
        std::max(gravityWaveSpeedMetersPerSecond, 1.0e-3);
    const double maximumSafeLiveSubstepSeconds =
        std::min(kSurfaceDomainSafeLiveSubstepSeconds, planetCflSafeStepSeconds);

    std::uint64_t substepsPerRequestedStep = 1ULL;
    std::uint64_t totalLiveSubsteps = 0ULL;
    double executedSubstepDeltaSeconds = options.stepDeltaSeconds;
    if (options.liveStepCount > 0ULL) {
        const double rawSubsteps = std::ceil(options.stepDeltaSeconds / maximumSafeLiveSubstepSeconds);
        if (!std::isfinite(rawSubsteps) ||
            rawSubsteps > static_cast<double>(kMaximumLiveSubstepBudget) ||
            static_cast<std::uint64_t>(rawSubsteps) > kMaximumLiveSubstepBudget / options.liveStepCount) {
            std::fprintf(
                stderr,
                "[diagnostics] Requested live span (%llu x %.4f s = %.2f s) exceeds the CFL-safe explicit live substep budget (%llu substeps at <= %.4f s/substep). Use --jump-days <days> for long-duration radiative/geothermal evolution.\n",
                static_cast<unsigned long long>(options.liveStepCount),
                options.stepDeltaSeconds,
                static_cast<double>(options.liveStepCount) * options.stepDeltaSeconds,
                static_cast<unsigned long long>(kMaximumLiveSubstepBudget),
                maximumSafeLiveSubstepSeconds
            );
            return false;
        }
        substepsPerRequestedStep = std::max<std::uint64_t>(1ULL, static_cast<std::uint64_t>(rawSubsteps));
        totalLiveSubsteps = options.liveStepCount * substepsPerRequestedStep;
        executedSubstepDeltaSeconds = options.stepDeltaSeconds / static_cast<double>(substepsPerRequestedStep);
    }

    render::simulation::GpuSimulationEngine gpuSimulationEngine;
    if (!gpuSimulationEngine.initialize(graphicsDevice, worldState)) {
        std::fprintf(stderr, "[diagnostics] GpuSimulationEngine initialization failed.\n");
        return false;
    }
    const auto initializationEnd = std::chrono::steady_clock::now();
    const double initializationMilliseconds =
        std::chrono::duration<double, std::milli>(initializationEnd - initializationStart).count();

    const auto liveRunStart = std::chrono::steady_clock::now();
    constexpr std::uint64_t kCommandBatchSize = 60ULL;
    for (std::uint64_t batchStart = 0ULL; batchStart < totalLiveSubsteps; batchStart += kCommandBatchSize) {
        const std::uint64_t batchEnd = std::min(batchStart + kCommandBatchSize, totalLiveSubsteps);
        SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        if (commandBuffer == nullptr) {
            std::fprintf(stderr, "[diagnostics] Failed to acquire GPU command buffer during live stepping.\n");
            return false;
        }
        for (std::uint64_t stepIndex = batchStart; stepIndex < batchEnd; ++stepIndex) {
            engine::world::advanceWorldSimulationClock(worldState, executedSubstepDeltaSeconds);
            worldState.completedSimulationSteps += 1ULL;
            gpuSimulationEngine.dispatchFrameSimulation(
                commandBuffer,
                worldState,
                executedSubstepDeltaSeconds,
                glm::vec3{0.0f, 2.0f, 0.0f},
                glm::vec3{0.0f, -0.5f, -0.866f},
                false
            );
        }
        SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
        gpuSimulationEngine.trackSubmittedFence(fence, false, &worldState);
        if (fence == nullptr) {
            std::fprintf(stderr, "[diagnostics] Failed to submit GPU command buffer during live stepping.\n");
            return false;
        }
    }
    SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
    const auto liveRunEnd = std::chrono::steady_clock::now();
    const double liveRunMilliseconds =
        std::chrono::duration<double, std::milli>(liveRunEnd - liveRunStart).count();

    double liveCourantNumber = 0.0;
    double jumpRunMilliseconds = 0.0;
    if (options.jumpDurationSeconds > 0.0) {
        if (totalLiveSubsteps > 0ULL) {
            if (!gpuSimulationEngine.syncCurrentPlanetStateBlocking(worldState)) {
                std::fprintf(stderr, "[diagnostics] GPU planet state readback before radiative jump failed.\n");
                return false;
            }
            liveCourantNumber = worldState.latestPlanetDiagnostics.courantFriedrichsLewyNumber;
        }
        const auto jumpStart = std::chrono::steady_clock::now();
        SDL_GPUCommandBuffer* jumpCommandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        if (jumpCommandBuffer == nullptr) {
            std::fprintf(stderr, "[diagnostics] Failed to acquire GPU command buffer for radiative jump.\n");
            return false;
        }
        gpuSimulationEngine.dispatchRadiativeTimeJump(jumpCommandBuffer, worldState, options.jumpDurationSeconds);
        SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(jumpCommandBuffer);
        gpuSimulationEngine.trackSubmittedFence(fence, false, &worldState);
        if (fence == nullptr) {
            std::fprintf(stderr, "[diagnostics] Failed to submit GPU command buffer for radiative jump.\n");
            return false;
        }
        SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
        const auto jumpEnd = std::chrono::steady_clock::now();
        jumpRunMilliseconds = std::chrono::duration<double, std::milli>(jumpEnd - jumpStart).count();
    }

    if (!gpuSimulationEngine.syncCurrentPlanetStateBlocking(worldState)) {
        std::fprintf(stderr, "[diagnostics] GPU planet state readback failed.\n");
        return false;
    }

    return printLiveDiagnosticReport(graphicsDevice, worldState, options, {
        initializationMilliseconds,
        liveRunMilliseconds,
        jumpRunMilliseconds,
        executedSubstepDeltaSeconds,
        totalLiveSubsteps,
        liveCourantNumber,
    });
}

} // namespace derivean::application::tool
