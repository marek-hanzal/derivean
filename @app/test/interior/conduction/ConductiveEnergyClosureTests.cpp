#include "interior/conduction/ConductionChecks.hpp"

#include "interior/fixture/InteriorWarpFixture.hpp"

#include "device/service/GraphicsDevice.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"
#include "world/type/SimulationWorldState.hpp"

#include "interior/radiogenic/fn/ComputeRadiogenicHeating.hpp"
#include "material/fn/MaterialCatalog.hpp"
#include "material/fn/PhaseEquilibrium.hpp"
#include "planet/fn/InitializePlanetState.hpp"
#include "voxel/fn/SurfaceAnchorFunctions.hpp"
#include "world/lifecycle/fn/SimulationWorldLifecycle.hpp"
#include "world/time/fn/WorldSimulationClock.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>

namespace derivean::application::test::interior::conduction {

// 1. Slice 4.1 (#93): Homogeneous conductive GPU 48-bit 5-term energy closure & analytic radiogenic accounting
//    across 60 Hz live steps, +1y, +10y, and +100y (monotonic conductive flux decay as crust thickens).
bool verifyConductiveEnergyClosure(const render::device::GraphicsDevice& graphicsDevice) {
    using namespace derivean::simulation;

    engine::world::SimulationWorldState gpuWorld = engine::world::createInitialSimulationWorld(93ULL);
    gpuWorld.planetConfiguration.initialWaveAmplitudeMeters = 0.0;
    gpuWorld.planetConfiguration.initialTemperatureAnomalyKelvin = 0.0;
    gpuWorld.planetConfiguration.interiorConfiguration.enableMantleConvectionAndPlumes = false;
    gpuWorld.initialPlanetState = planet::initializePlanetState(gpuWorld.planetGrid, gpuWorld.planetConfiguration);
    gpuWorld.currentPlanetState = gpuWorld.initialPlanetState;

    render::simulation::GpuSimulationEngine gpuEngine;
    if (!gpuEngine.initialize(graphicsDevice, gpuWorld)) {
        return false;
    }

    // 60 live 60 Hz steps on initial molten magma ocean.
    {
        SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        for (int step = 0; step < 60; ++step) {
            const double dt = engine::world::consumeFrameSimulationDeltaSeconds(gpuWorld, 1.0 / 60.0);
            gpuEngine.dispatchFrameSimulation(
                cmd, gpuWorld, dt, glm::vec3{0.0f, 2.0f, 0.0f}, glm::vec3{0.0f, -1.0f, 0.0f}, false
            );
        }
        SDL_SubmitGPUCommandBuffer(cmd);
        SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
    }
    if (!gpuEngine.syncCurrentPlanetStateBlocking(gpuWorld)) {
        gpuEngine.shutdown();
        return false;
    }
    const auto gpuLiveDiag = gpuWorld.latestPlanetDiagnostics;
    const double liveSurfaceNormDrift = std::abs(computeSurfaceNormalizedBudgetResidual(gpuWorld));

    // +1y jump -> +9y jump (= 10y) -> 60 live 60 Hz steps on solidified crust -> +90y jump (= 100y).
    {
        SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        gpuEngine.dispatchRadiativeTimeJump(cmd, gpuWorld, interiorJulianYearSeconds);
        SDL_SubmitGPUCommandBuffer(cmd);
        SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
    }
    if (!gpuEngine.syncCurrentPlanetStateBlocking(gpuWorld)) {
        gpuEngine.shutdown();
        return false;
    }
    const auto gpu1yDiag = gpuWorld.latestPlanetDiagnostics;

    {
        SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        gpuEngine.dispatchRadiativeTimeJump(cmd, gpuWorld, 9.0 * interiorJulianYearSeconds);
        SDL_SubmitGPUCommandBuffer(cmd);
        SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
    }

    {
        SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        for (int step = 0; step < 60; ++step) {
            const double dt = engine::world::consumeFrameSimulationDeltaSeconds(gpuWorld, 1.0 / 60.0);
            gpuEngine.dispatchFrameSimulation(
                cmd, gpuWorld, dt, glm::vec3{0.0f, 2.0f, 0.0f}, glm::vec3{0.0f, -1.0f, 0.0f}, false
            );
        }
        SDL_SubmitGPUCommandBuffer(cmd);
        SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
    }
    if (!gpuEngine.syncCurrentPlanetStateBlocking(gpuWorld)) {
        gpuEngine.shutdown();
        return false;
    }
    const auto gpu10yDiag = gpuWorld.latestPlanetDiagnostics;
    const double drift10ySurfaceNorm = std::abs(computeSurfaceNormalizedBudgetResidual(gpuWorld));

    {
        SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        gpuEngine.dispatchRadiativeTimeJump(cmd, gpuWorld, 90.0 * interiorJulianYearSeconds);
        SDL_SubmitGPUCommandBuffer(cmd);
        SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
    }
    const bool synced100y = gpuEngine.syncCurrentPlanetStateBlocking(gpuWorld);
    gpuEngine.shutdown();
    if (!synced100y) {
        return false;
    }
    const auto gpu100yDiag = gpuWorld.latestPlanetDiagnostics;
    const double drift100ySurfaceNorm = std::abs(computeSurfaceNormalizedBudgetResidual(gpuWorld));

    const auto& interiorCfg = gpuWorld.planetConfiguration.interiorConfiguration;
    const double totalMantleMassKg =
        gpuWorld.planetGrid.totalSurfaceAreaSquareMeters *
        interiorCfg.mantleReferenceDensityKilogramsPerCubicMeter *
        interiorCfg.mantleEffectiveThermalThicknessMeters;
    const double analyticRadiogenic10yJoules =
        totalMantleMassKg *
        simulation::interior::computeIntervalRadiogenicSpecificEnergyJoulesPerKilogram(
            interiorCfg,
            gpuWorld.planetConfiguration.astronomyConfiguration.initialEpochAgeSeconds,
            gpu10yDiag.elapsedTimeSeconds
        );
    const double radiogenicRelErr =
        std::abs(gpu10yDiag.totalRadiogenicEnergyJoules - analyticRadiogenic10yJoules) /
        std::max(analyticRadiogenic10yJoules, 1.0);

    std::printf(
        "[test-gpu] #93 Slice 4.1 GPU (+10y -> +100y): crust=%.2f->%.2f m q_geo=%.2f->%.2f W/m^2 P_rad=%.1f TW | radAnalyticErr=%.2e | budgetDrift=%+.2e (surfNorm=%.2e)\n",
        gpu10yDiag.meanCrustThicknessMeters,
        gpu100yDiag.meanCrustThicknessMeters,
        gpu10yDiag.meanBasalGeothermalFluxWattsPerSquareMeter,
        gpu100yDiag.meanBasalGeothermalFluxWattsPerSquareMeter,
        gpu10yDiag.instantaneousRadiogenicPowerWatts * 1.0e-12,
        radiogenicRelErr,
        gpu100yDiag.relativeEnergyBudgetDrift,
        drift100ySurfaceNorm
    );

    if (gpuLiveDiag.totalRadiogenicEnergyJoules <= 0.0 ||
        std::abs(gpuLiveDiag.relativeEnergyBudgetDrift) > 1.0e-10 ||
        liveSurfaceNormDrift > 1.0e-7 ||
        gpu1yDiag.meanCrustThicknessMeters <= 0.0 ||
        gpu10yDiag.meanCrustThicknessMeters <= gpu1yDiag.meanCrustThicknessMeters ||
        gpu100yDiag.meanCrustThicknessMeters <= gpu10yDiag.meanCrustThicknessMeters ||
        gpu100yDiag.meanBasalGeothermalFluxWattsPerSquareMeter >=
            gpu10yDiag.meanBasalGeothermalFluxWattsPerSquareMeter ||
        radiogenicRelErr > 1.0e-3 ||
        std::abs(gpu10yDiag.relativeEnergyBudgetDrift) > 1.0e-10 ||
        drift10ySurfaceNorm > 1.0e-7 ||
        std::abs(gpu100yDiag.relativeEnergyBudgetDrift) > 1.0e-10 ||
        drift100ySurfaceNorm > 1.0e-7) {
        std::fprintf(
            stderr,
            "[test-gpu] FAILED (#93 GPU conservation): crust(1y/10y/100y)=%.2f/%.2f/%.2f m radErr=%.3e drift(live/10y/100y)=%.3e/%.3e/%.3e\n",
            gpu1yDiag.meanCrustThicknessMeters,
            gpu10yDiag.meanCrustThicknessMeters,
            gpu100yDiag.meanCrustThicknessMeters,
            radiogenicRelErr,
            liveSurfaceNormDrift, drift10ySurfaceNorm, drift100ySurfaceNorm
        );
        return false;
    }
    return true;
}

} // namespace derivean::application::test::interior::conduction
