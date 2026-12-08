#include "device/service/GraphicsDevice.hpp"
#include "gpu/constant/GpuSurfaceDomainConstants.hpp"
#include "gpu/type/GpuSurfaceCellState.hpp"
#include "surface/ledger/fn/ReadSurfaceDomainLedger.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"
#include "surface/fixture/SurfaceCellIndex.hpp"
#include "world/lifecycle/fn/SimulationWorldLifecycle.hpp"
#include "world/transition/fn/RequestSurfaceTransition.hpp"
#include "world/time/fn/WorldSimulationClock.hpp"
#include "world/time/fn/OrbitalTimeWarp.hpp"
#include "GpuContractTests.hpp"

#include "material/fn/PhaseEquilibrium.hpp"
#include "planet/fn/InitializePlanetState.hpp"

#include <array>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <vector>

namespace derivean::application::test {

bool verifyStaleOrbitalSurfaceEpoch220(const render::device::GraphicsDevice& graphicsDevice) {
    constexpr double secondsPerDay = 86400.0;
    constexpr float perturbedDepthMeters = 5.0f;
    constexpr std::uint32_t surfaceCenter = engine::gpu::gpuSurfaceDomainHalfDimension;
    const std::size_t centerIndex = flatSurfaceIndex(0U, surfaceCenter, surfaceCenter);
    auto worldState = engine::world::createInitialSimulationWorld(42ULL);
    auto& configuration = worldState.planetConfiguration;
    configuration.primaryFluidMaterial = simulation::material::MaterialIdentifier::Water;
    configuration.referenceFluidDepthMeters = 1.0;
    configuration.initialMeanTemperatureKelvin = 290.0;
    configuration.initialWaveAmplitudeMeters = 0.0;
    configuration.initialTemperatureAnomalyKelvin = 0.0;
    configuration.astronomyConfiguration.enableSolarInsolation = false;
    configuration.interiorConfiguration.enableInteriorGeothermalHeat = false;
    worldState.initialPlanetState = simulation::planet::initializePlanetState(worldState.planetGrid, configuration);
    worldState.currentPlanetState = worldState.initialPlanetState;
    worldState.isSimulationPaused = true;
    engine::world::switchActiveViewMode(worldState, engine::camera::ViewMode::SurfaceVoxels);
    const auto landingDirection = worldState.surfaceAnchor.anchorDirection;

    render::simulation::GpuSimulationEngine simulationEngine;
    if (!simulationEngine.initialize(graphicsDevice, worldState)) {
        return false;
    }
    std::vector<engine::gpu::GpuSurfaceCellState> surfaceBefore;
    std::vector<engine::gpu::GpuSurfaceCellState> surfaceAfter;
    std::array<render::simulation::SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount> ledgerBefore{};
    std::array<render::simulation::SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount> ledgerAfter{};
    const auto seedSurfaceDisturbance = [&] {
        if (!simulationEngine.downloadActiveSurfaceStates(surfaceBefore)) {
            return false;
        }
        auto& center = surfaceBefore[centerIndex];
        const double specificEnthalpy = simulation::material::computeSpecificEnthalpyEquivalentKelvin(
            center.temperatureKelvin, simulation::material::MaterialIdentifier::Water
        );
        center.fluidDepthMeters = perturbedDepthMeters;
        center.depthTemperatureProduct = static_cast<float>(perturbedDepthMeters * specificEnthalpy);
        center.depthTemperatureProductLow = 0.0f;
        return simulationEngine.uploadSurfaceStatesBlocking(surfaceBefore);
    };
    const auto submitFrame = [&](bool runOrbitalWarp, double liveDurationSeconds) {
        SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        if (commandBuffer == nullptr) {
            return false;
        }
        simulationEngine.beginFrameSubmission(commandBuffer, worldState);
        const bool warpStarted = !runOrbitalWarp || simulationEngine.dispatchOrbitalTimeWarpBudget(
            commandBuffer, worldState, 8U
        ) > 0U;
        if (liveDurationSeconds > 0.0) {
            engine::world::advanceWorldSimulationClock(worldState, liveDurationSeconds);
            worldState.completedSimulationSteps += 1ULL;
        }
        simulationEngine.dispatchFrameSimulation(
            commandBuffer, worldState, liveDurationSeconds,
            glm::vec3{0.0f, 2.0f, 0.0f}, glm::vec3{0.0f, -1.0f, 0.0f}, true
        );
        SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
        const bool submitted = fence != nullptr;
        simulationEngine.trackSubmittedFence(fence, true, &worldState);
        simulationEngine.pollCompletedReadbacks(worldState, true);
        return submitted && warpStarted;
    };

    if (!seedSurfaceDisturbance()) {
        return false;
    }
    engine::world::queueOrbitalTimeWarpDuration(worldState, secondsPerDay);
    simulationEngine.preparePendingSurfaceTransition(worldState);
    if (!submitFrame(true, 0.0) || engine::world::remainingOrbitalTimeJumpSeconds(worldState) != 0.0 ||
        worldState.activeViewMode != engine::camera::ViewMode::OrbitalGlobe ||
        worldState.activeSurfaceBufferMacroEpoch == worldState.orbitalMacroEpoch) {
        std::fprintf(stderr, "[test-gpu] FAILED (#220): orbital warp did not invalidate the active surface\n");
        return false;
    }

    // Both kinds of planet steps must preserve the stale surface. The diagnostic copy proves the planet still advances.
    const auto verifyStaleFrame = [&](const char* label, double liveDurationSeconds, double radiativeJumpSeconds) {
        if (!simulationEngine.downloadActiveSurfaceStates(surfaceBefore) ||
            !simulationEngine.downloadSurfaceBoundaryLedger(ledgerBefore)) {
            return false;
        }
        const double timeBefore = worldState.elapsedSimulationSeconds;
        const std::uint64_t stepsBefore = worldState.completedSimulationSteps;
        const double radiatedEnergyBefore = worldState.latestPlanetDiagnostics.totalRadiatedEnergyJoules;
        simulationEngine.preparePendingSurfaceTransition(worldState);
        worldState.pendingRadiativeTimeJumpSeconds = radiativeJumpSeconds;
        if (!submitFrame(false, liveDurationSeconds) ||
            !simulationEngine.downloadActiveSurfaceStates(surfaceAfter) ||
            !simulationEngine.downloadSurfaceBoundaryLedger(ledgerAfter) || surfaceBefore.size() != surfaceAfter.size()) {
            return false;
        }
        const auto& diagnostics = worldState.latestPlanetDiagnostics;
        const bool planetAdvanced = diagnostics.elapsedTimeSeconds == timeBefore + liveDurationSeconds + radiativeJumpSeconds &&
            diagnostics.completedStepCount == stepsBefore + 1ULL &&
            diagnostics.totalRadiatedEnergyJoules > radiatedEnergyBefore &&
            std::abs(diagnostics.relativeMassDrift) < 1.0e-5 && std::abs(diagnostics.relativeEnergyBudgetDrift) < 1.0e-5;
        std::size_t changedDepthCount = 0U;
        for (std::size_t index = 0U; index < surfaceAfter.size(); ++index) {
            changedDepthCount += surfaceBefore[index].fluidDepthMeters != surfaceAfter[index].fluidDepthMeters;
        }
        const bool surfacePreserved = std::memcmp(
            surfaceBefore.data(), surfaceAfter.data(), surfaceBefore.size() * sizeof(surfaceBefore.front())
        ) == 0 && std::memcmp(ledgerBefore.data(), ledgerAfter.data(), sizeof(ledgerBefore)) == 0;
        const bool stillStale = worldState.activeViewMode == engine::camera::ViewMode::OrbitalGlobe &&
            worldState.activeSurfaceBufferMacroEpoch != worldState.orbitalMacroEpoch;
        const bool passed = planetAdvanced && surfacePreserved && stillStale;
        std::fprintf(
            passed ? stdout : stderr,
            "[test-gpu] #220 %s: %s, planet advanced=%d, changed depths=%zu, center %.6f -> %.6f m\n",
            label, passed ? "PASS" : "FAIL", planetAdvanced, changedDepthCount,
            surfaceBefore[centerIndex].fluidDepthMeters, surfaceAfter[centerIndex].fluidDepthMeters
        );
        return passed;
    };

    worldState.isSimulationPaused = false;
    const double liveDurationSeconds = engine::world::kCanonicalMicroStepSeconds;
    const bool liveStayedOnPlanet = verifyStaleFrame("live after warp", liveDurationSeconds, 0.0);
    const bool jumpStayedOnPlanet = verifyStaleFrame("radiative after warp", 0.0, secondsPerDay / 4.0);
    engine::world::landAtPlanetDirection(worldState, landingDirection);
    simulationEngine.preparePendingSurfaceTransition(worldState);
    if (worldState.activeViewMode != engine::camera::ViewMode::SurfaceVoxels ||
        worldState.activeSurfaceBufferMacroEpoch != worldState.orbitalMacroEpoch ||
        !seedSurfaceDisturbance() || !submitFrame(false, liveDurationSeconds) ||
        !simulationEngine.downloadActiveSurfaceStates(surfaceAfter)) {
        std::fprintf(stderr, "[test-gpu] FAILED (#220): landing did not ready the surface for a live step\n");
        return false;
    }
    const bool resumedSurfaceEvolution = surfaceAfter[centerIndex].fluidDepthMeters < perturbedDepthMeters;
    std::fprintf(
        resumedSurfaceEvolution ? stdout : stderr, "[test-gpu] #220 first step after landing: %s, center %.6f -> %.6f m\n",
        resumedSurfaceEvolution ? "PASS" : "FAIL", perturbedDepthMeters, surfaceAfter[centerIndex].fluidDepthMeters
    );

    // Orbital view also keeps evolving a surface that still belongs to the current epoch.
    engine::world::switchActiveViewMode(worldState, engine::camera::ViewMode::OrbitalGlobe);
    if (!seedSurfaceDisturbance() || !submitFrame(false, liveDurationSeconds) ||
        !simulationEngine.downloadActiveSurfaceStates(surfaceAfter)) {
        return false;
    }
    const bool currentOrbitEvolvedSurface = worldState.activeViewMode == engine::camera::ViewMode::OrbitalGlobe &&
        worldState.activeSurfaceBufferMacroEpoch == worldState.orbitalMacroEpoch &&
        surfaceAfter[centerIndex].fluidDepthMeters < perturbedDepthMeters;
    std::fprintf(
        currentOrbitEvolvedSurface ? stdout : stderr, "[test-gpu] #220 current surface in orbit: %s\n",
        currentOrbitEvolvedSurface ? "PASS" : "FAIL"
    );
    return liveStayedOnPlanet && jumpStayedOnPlanet && resumedSurfaceEvolution && currentOrbitEvolvedSurface;
}

} // namespace derivean::application::test
