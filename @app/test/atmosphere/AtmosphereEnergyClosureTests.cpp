#include "atmosphere/fixture/AtmosphereTestFixture.hpp"

#include "device/service/GraphicsDevice.hpp"
#include "gpu/type/GpuPlanetAtmosphereCellState.hpp"
#include "pipeline/fn/CompileProductionSimulationPlan.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"

#include <SDL3/SDL_gpu.h>
#include <array>
#include <cmath>
#include <cstdio>
#include <vector>

namespace derivean::application::test::atmosphere {

bool verifyAtmosphereSevenTermClosure(const render::device::GraphicsDevice& graphicsDevice) {
    AtmosphereWorldOptions options{};
    options.randomSeed = 3832ULL;
    options.enablePlanetaryAtmosphere = true;
    options.enableRadiativeCoolingToSpace = true;
    options.enableSolarInsolation = true;
    options.enableInteriorGeothermalHeat = true;
    options.enableRadiogenicDecay = true;
    options.enableMantleConvectionAndPlumes = true;
    options.enableDifferentiationAndIsostasy = true;
    options.initialMeanTemperatureKelvin = 2250.0;
    options.referenceFluidDepthMeters = 2000.0;

    engine::world::SimulationWorldState worldState = createAtmosphereContractWorld(options);
    render::simulation::GpuSimulationEngine simulationEngine;
    if (!simulationEngine.initialize(graphicsDevice, worldState)) {
        return false;
    }

    const auto expectedPlan = simulation::pipeline::compileProductionSimulationPlan(worldState.planetConfiguration);
    if (!advanceLiveGpuStepsAndSync(graphicsDevice, simulationEngine, worldState, 60, 1.0 / 60.0)) {
        simulationEngine.shutdown();
        return false;
    }
    const auto liveDiagnostics = worldState.latestPlanetDiagnostics;
    const double liveNormalizedResidual = std::abs(computeSurfaceAndAtmosphereNormalizedEnergyResidual(worldState));
    const auto liveTrace = simulationEngine.executionDispatchTrace();

    // Verify rollback of activePlanetAtmosphereBuffer() on cancelled command buffer (#134).
    const SDL_GPUBuffer* atmosphereBufferBeforeCancel = simulationEngine.activePlanetAtmosphereBuffer();
    {
        SDL_GPUCommandBuffer* cancelledBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        if (cancelledBuffer == nullptr) {
            simulationEngine.shutdown();
            return false;
        }
        simulationEngine.dispatchRadiativeTimeJump(cancelledBuffer, worldState, julianYearSeconds);
        SDL_CancelGPUCommandBuffer(cancelledBuffer);
        simulationEngine.trackSubmittedFence(nullptr);
    }
    const bool rollbackPreserved =
        atmosphereBufferBeforeCancel != nullptr &&
        simulationEngine.activePlanetAtmosphereBuffer() == atmosphereBufferBeforeCancel;

    if (!advanceRadiativeTimeJumpsAndSync(graphicsDevice, simulationEngine, worldState, 1, 10.0 * julianYearSeconds)) {
        simulationEngine.shutdown();
        return false;
    }
    const auto jumpTenYearDiagnostics = worldState.latestPlanetDiagnostics;
    const double jumpTenYearNormalizedResidual =
        std::abs(computeSurfaceAndAtmosphereNormalizedEnergyResidual(worldState));
    const auto jumpTrace = simulationEngine.executionDispatchTrace();

    const bool passMasksMatch =
        expectedPlan.isValid &&
        liveTrace.lastPlanetStepPassMask == expectedPlan.planetStepGraph.activeDispatchPassIdentifierMask &&
        jumpTrace.lastPlanetRadiativeJumpPassMask ==
            expectedPlan.planetRadiativeJumpGraph.activeDispatchPassIdentifierMask;

    constexpr std::array<double, 2> warpIncrementYears = {990.0, 99000.0};
    constexpr std::array<const char*, 2> milestoneLabels = {"+1ky", "+100ky"};
    for (std::size_t milestoneIndex = 0U; milestoneIndex < warpIncrementYears.size(); ++milestoneIndex) {
        if (!advanceOrbitalWarpYearsAndSync(
                graphicsDevice, simulationEngine, worldState, warpIncrementYears[milestoneIndex], 256U
            )) {
            simulationEngine.shutdown();
            return false;
        }
        const auto& milestoneDiagnostics = worldState.latestPlanetDiagnostics;
        const double milestoneNormalizedResidual =
            std::abs(computeSurfaceAndAtmosphereNormalizedEnergyResidual(worldState));
        const bool milestoneHealthy =
            std::isfinite(milestoneDiagnostics.relativeAtmosphereMassDrift) &&
            std::isfinite(milestoneDiagnostics.relativeEnergyBudgetDrift) &&
            std::isfinite(milestoneDiagnostics.meanLowerAtmosphereTemperatureKelvin) &&
            std::isfinite(milestoneDiagnostics.meanUpperAtmosphereTemperatureKelvin) &&
            std::abs(milestoneDiagnostics.relativeAtmosphereMassDrift) < 1.0e-10 &&
            std::abs(milestoneDiagnostics.relativeEnergyBudgetDrift) < 1.0e-8 &&
            milestoneNormalizedResidual < 1.0e-6 &&
            milestoneDiagnostics.meanLowerAtmosphereTemperatureKelvin > 1.0 &&
            milestoneDiagnostics.meanUpperAtmosphereTemperatureKelvin > 1.0;
        if (!milestoneHealthy) {
            std::fprintf(
                stderr,
                "[test-atmosphere] FAILED (7-term closure %s): atmosphereMassDrift=%.3e energyDrift=%.3e "
                "surfaceAtmosphereResidual=%.3e lowerKelvin=%.2f upperKelvin=%.2f\n",
                milestoneLabels[milestoneIndex],
                milestoneDiagnostics.relativeAtmosphereMassDrift,
                milestoneDiagnostics.relativeEnergyBudgetDrift,
                milestoneNormalizedResidual,
                milestoneDiagnostics.meanLowerAtmosphereTemperatureKelvin,
                milestoneDiagnostics.meanUpperAtmosphereTemperatureKelvin
            );
            simulationEngine.shutdown();
            return false;
        }
    }

    std::vector<engine::gpu::GpuPlanetAtmosphereCellState> atmosphereStates;
    const bool downloadedAtmosphere = simulationEngine.downloadActivePlanetAtmosphereStates(atmosphereStates);
    simulationEngine.shutdown();

    const auto& finalDiagnostics = worldState.latestPlanetDiagnostics;
    const bool bufferMatchesState =
        downloadedAtmosphere &&
        atmosphereStates.size() == worldState.planetGrid.totalCellCount &&
        std::abs(
            static_cast<double>(atmosphereStates[0U].lowerLayerTemperatureKelvin) -
            worldState.currentPlanetState.atmosphereLowerLayerTemperatureKelvin[0U]
        ) < 1.0e-4;

    const bool liveAndJumpHealthy =
        rollbackPreserved &&
        passMasksMatch &&
        bufferMatchesState &&
        std::abs(liveDiagnostics.relativeAtmosphereMassDrift) < 1.0e-10 &&
        std::abs(liveDiagnostics.relativeEnergyBudgetDrift) < 1.0e-9 &&
        liveNormalizedResidual < 1.0e-7 &&
        std::abs(jumpTenYearDiagnostics.relativeAtmosphereMassDrift) < 1.0e-10 &&
        std::abs(jumpTenYearDiagnostics.relativeEnergyBudgetDrift) < 1.0e-9 &&
        jumpTenYearNormalizedResidual < 1.0e-7;
    if (!liveAndJumpHealthy) {
        std::fprintf(
            stderr,
            "[test-atmosphere] FAILED (7-term closure live/+10y): rollback=%d passMasks=%d bufferMatch=%d "
            "live(mass=%.2e energy=%.2e residual=%.2e) jump10y(mass=%.2e energy=%.2e residual=%.2e)\n",
            rollbackPreserved ? 1 : 0,
            passMasksMatch ? 1 : 0,
            bufferMatchesState ? 1 : 0,
            liveDiagnostics.relativeAtmosphereMassDrift,
            liveDiagnostics.relativeEnergyBudgetDrift,
            liveNormalizedResidual,
            jumpTenYearDiagnostics.relativeAtmosphereMassDrift,
            jumpTenYearDiagnostics.relativeEnergyBudgetDrift,
            jumpTenYearNormalizedResidual
        );
        return false;
    }

    std::printf(
        "[test-atmosphere] 7-term closure (live/+10y/+1ky/+100ky): massDrift=%+.2e liveEnergyDrift=%+.2e "
        "warp100kyEnergyDrift=%+.2e surface=%.1f K lower=%.1f K upper=%.1f K\n",
        finalDiagnostics.relativeAtmosphereMassDrift,
        liveDiagnostics.relativeEnergyBudgetDrift,
        finalDiagnostics.relativeEnergyBudgetDrift,
        finalDiagnostics.meanTemperatureKelvin,
        finalDiagnostics.meanLowerAtmosphereTemperatureKelvin,
        finalDiagnostics.meanUpperAtmosphereTemperatureKelvin
    );
    return true;
}

} // namespace derivean::application::test::atmosphere
