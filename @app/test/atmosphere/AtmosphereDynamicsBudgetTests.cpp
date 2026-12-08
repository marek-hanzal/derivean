#include "atmosphere/fixture/AtmosphereTestFixture.hpp"

#include "device/service/GraphicsDevice.hpp"
#include "frame/fn/RecordSimulationAndCaptureTelemetry.hpp"
#include "gpu/type/GpuPlanetAtmosphereCellState.hpp"
#include "pipeline/fn/CompileProductionSimulationPlan.hpp"
#include "planet/atmosphere/fn/AtmosphereDynamicsContract.hpp"
#include "planet/diagnostics/fn/ComputePlanetDiagnostics.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"
#include "time/fn/SimulationClockOperations.hpp"
#include "world/time/fn/WorldSimulationClock.hpp"
#include "world/type/FrameDiagnosticReport.hpp"

#include <SDL3/SDL_gpu.h>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <vector>

namespace derivean::application::test::atmosphere {

bool verifyCoupledSolarRadiativeDynamicsClosure(const render::device::GraphicsDevice& graphicsDevice) {
    AtmosphereWorldOptions options{};
    options.randomSeed = 3843ULL;
    options.enablePlanetaryAtmosphere = true;
    options.enableRadiativeCoolingToSpace = true;
    options.enableSolarInsolation = true;
    options.enableInteriorGeothermalHeat = true;
    options.enableRadiogenicDecay = true;
    options.initialMeanTemperatureKelvin = 310.0;
    options.referenceFluidDepthMeters = 200.0;
    options.atmosphereConfiguration.enableAtmosphericDynamics = true;

    engine::world::SimulationWorldState worldState = createAtmosphereContractWorld(options);
    const auto expectedPlan = simulation::pipeline::compileProductionSimulationPlan(worldState.planetConfiguration);

    render::simulation::GpuSimulationEngine simulationEngine;
    if (!simulationEngine.initialize(graphicsDevice, worldState)) {
        return false;
    }
    const bool evolved = advanceAtmosphereDynamicsStepsAndSync(
        graphicsDevice, simulationEngine, worldState, 4, 21600.0
    );
    const auto dispatchTrace = simulationEngine.executionDispatchTrace();
    simulationEngine.shutdown();
    if (!evolved) {
        return false;
    }

    const auto& diagnostics = worldState.latestPlanetDiagnostics;
    const double surfaceAtmosphereResidual = std::abs(computeSurfaceAndAtmosphereNormalizedEnergyResidual(worldState));
    const double courantLimit = worldState.planetConfiguration.atmosphereConfiguration.maximumAtmosphereCourantNumber;
    const bool passMaskMatches =
        expectedPlan.isValid &&
        dispatchTrace.lastPlanetStepPassMask == expectedPlan.planetStepGraph.activeDispatchPassIdentifierMask;
    const bool passed =
        passMaskMatches &&
        diagnostics.atmosphereCourantFriedrichsLewyNumber > 0.0 &&
        diagnostics.atmosphereCourantFriedrichsLewyNumber <= courantLimit + 1.0e-6 &&
        std::abs(diagnostics.relativeAtmosphereMassDrift) < 1.0e-10 &&
        std::abs(diagnostics.relativeEnergyBudgetDrift) < 1.0e-9 &&
        surfaceAtmosphereResidual < 1.0e-7;
    if (!passed) {
        std::fprintf(
            stderr,
            "[test-atmosphere-dynamics] FAILED (coupled solar+dynamics): passMask=%d courant=%.4f (limit=%.2f) "
            "massDrift=%.3e energyDrift=%.3e residual=%.3e\n",
            passMaskMatches ? 1 : 0, diagnostics.atmosphereCourantFriedrichsLewyNumber, courantLimit,
            diagnostics.relativeAtmosphereMassDrift, diagnostics.relativeEnergyBudgetDrift, surfaceAtmosphereResidual
        );
        return false;
    }
    return true;
}

bool verifyAtmosphereDynamicsMultiChunkBudget(const render::device::GraphicsDevice& graphicsDevice) {
    constexpr double hotAtmosphereTemperatureKelvin = 2250.0;
    constexpr double requestedStepDeltaSeconds = 7200.0;
    AtmosphereWorldOptions options{};
    options.randomSeed = 3847ULL;
    options.enablePlanetaryAtmosphere = true;
    options.enableRadiativeCoolingToSpace = false;
    options.enableSolarInsolation = false;
    options.initialMeanTemperatureKelvin = hotAtmosphereTemperatureKelvin;
    options.referenceFluidDepthMeters = 20.0;
    options.atmosphereConfiguration.enableAtmosphericDynamics = true;
    options.atmosphereConfiguration.enableDryConvectiveAdjustment = false;
    options.atmosphereConfiguration.sensibleHeatTransferCoefficient = 0.0;
    options.atmosphereConfiguration.initialLowerLayerTemperatureKelvin = hotAtmosphereTemperatureKelvin;
    options.atmosphereConfiguration.initialUpperLayerTemperatureKelvin = hotAtmosphereTemperatureKelvin;
    options.atmosphereConfiguration.maximumAtmosphereTemperatureKelvin = 4000.0;
    // Cap per-chunk budget so a 7,200 s Hadean step MUST split into >= 3 CFL-safe chunks without stretching dt.
    options.atmosphereConfiguration.maximumDynamicsSubstepsPerDispatch = 64U;

    engine::world::SimulationWorldState worldState = createAtmosphereContractWorld(options);
    const auto firstChunkSchedule = simulation::planet::computeAtmosphereDynamicsSubstepSchedule(
        worldState.planetConfiguration,
        worldState.planetGrid.minimumCellWidthMeters,
        requestedStepDeltaSeconds,
        hotAtmosphereTemperatureKelvin
    );
    if (!firstChunkSchedule.exceedsSingleDispatchBudget ||
        firstChunkSchedule.substepDeltaSeconds > firstChunkSchedule.maximumSafeSubstepSeconds * (1.0 + 1.0e-12)) {
        std::fprintf(
            stderr,
            "[test-atmosphere-dynamics] FAILED (multi-chunk setup): exceedsBudget=%d substep=%.3f safe=%.3f\n",
            firstChunkSchedule.exceedsSingleDispatchBudget ? 1 : 0,
            firstChunkSchedule.substepDeltaSeconds,
            firstChunkSchedule.maximumSafeSubstepSeconds
        );
        return false;
    }

    render::simulation::GpuSimulationEngine simulationEngine;
    if (!simulationEngine.initialize(graphicsDevice, worldState)) {
        return false;
    }
    const bool evolved = advanceAtmosphereDynamicsStepsAndSync(
        graphicsDevice, simulationEngine, worldState, 1, requestedStepDeltaSeconds
    );
    simulationEngine.shutdown();
    if (!evolved) {
        std::fprintf(stderr, "[test-atmosphere-dynamics] FAILED (multi-chunk GPU dispatch rejected)\n");
        return false;
    }

    const auto& diagnostics = worldState.latestPlanetDiagnostics;
    const double courantLimit = worldState.planetConfiguration.atmosphereConfiguration.maximumAtmosphereCourantNumber;
    const bool passed =
        std::abs(worldState.elapsedSimulationSeconds - requestedStepDeltaSeconds) < 1.0e-9 &&
        diagnostics.atmosphereCourantFriedrichsLewyNumber > 0.0 &&
        diagnostics.atmosphereCourantFriedrichsLewyNumber <= courantLimit + 1.0e-6 &&
        std::abs(diagnostics.relativeAtmosphereMassDrift) < 1.0e-9 &&
        std::abs(diagnostics.relativeEnergyBudgetDrift) < 1.0e-9;
    if (!passed) {
        std::fprintf(
            stderr,
            "[test-atmosphere-dynamics] FAILED (multi-chunk budget 2250 K): elapsed=%.3f courant=%.4f (limit=%.2f) "
            "massDrift=%.3e energyDrift=%.3e\n",
            worldState.elapsedSimulationSeconds, diagnostics.atmosphereCourantFriedrichsLewyNumber, courantLimit,
            diagnostics.relativeAtmosphereMassDrift, diagnostics.relativeEnergyBudgetDrift
        );
        return false;
    }

    std::printf(
        "[test-atmosphere-dynamics] multi-chunk CFL budget (2250 K, cap=64, +2h): requiredSubsteps=%u "
        "safeSubstep=%.2f s realizedCourant=%.3f (<=%.2f) massDrift=%+.2e energyDrift=%+.2e\n",
        firstChunkSchedule.totalRequiredSubstepCount, firstChunkSchedule.maximumSafeSubstepSeconds,
        diagnostics.atmosphereCourantFriedrichsLewyNumber, courantLimit,
        diagnostics.relativeAtmosphereMassDrift, diagnostics.relativeEnergyBudgetDrift
    );
    return true;
}

bool verifyDesktopTelemetryPathRejectedStepAtomicity(const render::device::GraphicsDevice& graphicsDevice) {
    AtmosphereWorldOptions options{};
    options.randomSeed = 383ULL;
    options.enablePlanetaryAtmosphere = true;
    options.enableRadiativeCoolingToSpace = true;
    options.enableSolarInsolation = false;
    options.initialMeanTemperatureKelvin = 400.0;
    options.referenceFluidDepthMeters = 1.0;
    options.atmosphereConfiguration.enableAtmosphericDynamics = true;
    options.atmosphereConfiguration.maximumDynamicsSubstepsPerDispatch = 1U;
    options.atmosphereConfiguration.referenceDynamicsWindSpeedAllowanceMetersPerSecond = 2.0e8;

    engine::world::SimulationWorldState worldState = createAtmosphereContractWorld(options);
    render::simulation::GpuSimulationEngine simulationEngine;
    if (!simulationEngine.initialize(graphicsDevice, worldState)) {
        return false;
    }
    std::vector<engine::gpu::GpuPlanetAtmosphereCellState> initialAtmosphere;
    if (!simulationEngine.downloadActivePlanetAtmosphereStates(initialAtmosphere)) {
        simulationEngine.shutdown();
        return false;
    }

    const double expectedAccumulatorSeconds = 2.0 * engine::world::kCanonicalMicroStepSeconds;
    worldState.microStepAccumulatorSeconds = expectedAccumulatorSeconds;
    SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
    if (commandBuffer == nullptr) {
        simulationEngine.shutdown();
        return false;
    }
    const auto report = application::frame::recordSimulationAndCaptureTelemetry(
        commandBuffer, simulationEngine, worldState, 16.0f / 9.0f, {0.5f, 0.5f}, 60.0, 1.0, true
    );
    SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
    const bool submitted = fence != nullptr && SDL_WaitForGPUFences(graphicsDevice.deviceHandle(), true, &fence, 1U);
    simulationEngine.trackSubmittedFence(fence, true);
    SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());

    std::vector<engine::gpu::GpuPlanetAtmosphereCellState> afterRejectionAtmosphere;
    const bool downloaded = simulationEngine.downloadActivePlanetAtmosphereStates(afterRejectionAtmosphere);

    // Also verify paused manual single-step preserves pendingSingleStepCount when rejected on a valid-fence frame.
    worldState.isSimulationPaused = true;
    worldState.pendingSingleStepCount = 1U;
    SDL_GPUCommandBuffer* singleStepCommands = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
    bool singleStepSubmitted = false;
    if (singleStepCommands != nullptr) {
        application::frame::recordSimulationAndCaptureTelemetry(
            singleStepCommands, simulationEngine, worldState, 16.0f / 9.0f, {0.5f, 0.5f}, 60.0, 1.0, false
        );
        SDL_GPUFence* singleFence = SDL_SubmitGPUCommandBufferAndAcquireFence(singleStepCommands);
        singleStepSubmitted =
            singleFence != nullptr && SDL_WaitForGPUFences(graphicsDevice.deviceHandle(), true, &singleFence, 1U);
        simulationEngine.trackSubmittedFence(singleFence, true);
        SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
    }
    simulationEngine.shutdown();

    const bool passed =
        submitted && downloaded && singleStepSubmitted &&
        worldState.completedSimulationSteps == 0ULL &&
        worldState.elapsedSimulationSeconds == 0.0 &&
        worldState.pendingSingleStepCount == 1U &&
        report.worldCompletedSimulationSteps == 0ULL &&
        simulation::time::toTotalSeconds(report.worldElapsedSimulationClock) == 0.0 &&
        std::abs(worldState.microStepAccumulatorSeconds - expectedAccumulatorSeconds) < 1.0e-12 &&
        initialAtmosphere.size() == afterRejectionAtmosphere.size() &&
        std::memcmp(
            initialAtmosphere.data(),
            afterRejectionAtmosphere.data(),
            initialAtmosphere.size() * sizeof(engine::gpu::GpuPlanetAtmosphereCellState)
        ) == 0;
    if (!passed) {
        std::fprintf(
            stderr,
            "[test-atmosphere-dynamics] FAILED (desktop telemetry rejection atomicity): submitted=%d steps=%llu "
            "elapsed=%.6f accumulator=%.6f\n",
            submitted ? 1 : 0, static_cast<unsigned long long>(worldState.completedSimulationSteps),
            worldState.elapsedSimulationSeconds, worldState.microStepAccumulatorSeconds
        );
        return false;
    }
    return true;
}

} // namespace derivean::application::test::atmosphere
