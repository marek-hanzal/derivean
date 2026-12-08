// Cohesive GPU contract tests for Slice 4.1 (#93), Slice 4.2b (#106), Slice 4.3 (#95), #140 mantle diffusion, and #141 piecewise enthalpy-regime geothermal exchange: GPU 48-bit energy closure, emergent 2-layer Rayleigh-Benard plumes, 3-layer separation, Shaw (1970) & Katz et al. (2003) melt-capped batch melting, crust age, Airy isostatic mountains/basins propagated to D0-D3 voxels, #95 mass-cap/remelt conservation, #140 Chebyshev mantle diffusivity invariance/conservation, #141 isothermal/mushy/multi-regime geothermal exchange, and same-seed A/B toggles (3953 lines).
#include "GpuContractTestHelpers.hpp"
#include "GpuContractTests.hpp"
#include "IsostaticReliefContractTests.hpp"

#include "interior/fn/InteriorProperties.hpp"
#include "material/fn/MaterialCatalog.hpp"
#include "material/fn/PhaseEquilibrium.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"
#include "planet/fn/InitializePlanetState.hpp"
#include "planet/fn/InspectPlanetState.hpp"
#include "sphere/fn/BuildVoronoiSphereGrid.hpp"
#include "voxel/fn/SurfaceAnchorFunctions.hpp"
#include "world/fn/SimulationWorldFunctions.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>

namespace derivean::application::test {

namespace {

double computeSurfaceNormalizedBudgetResidual(
    const engine::world::SimulationWorldState& world
) noexcept {
    const auto& diag = world.latestPlanetDiagnostics;
    const double residualJoules =
        (diag.totalThermalEnergyJoules - world.initialPlanetState.initialTotalThermalEnergyJoules) +
        diag.totalMantleEnergyDeltaJoules +
        diag.totalRadiatedEnergyJoules -
        diag.totalAbsorbedSolarEnergyJoules -
        diag.totalRadiogenicEnergyJoules;
    return residualJoules / std::max(world.initialPlanetState.initialTotalThermalEnergyJoules, 1.0);
}

// Advances planet-only multi-year tests through production Orbital Time-Warp (PlanetRadiativeJump on
// 40,962 SCVT cells in 256-step command buffers) without wasting 25x GPU work on discarded surface cells.
void advancePlanetOnlyWarpYears(
    const render::device::GraphicsDevice& graphicsDevice,
    render::simulation::GpuSimulationEngine& engine,
    engine::world::SimulationWorldState& world,
    double deltaYears
) {
    engine::world::switchActiveViewMode(world, engine::camera::ViewMode::OrbitalGlobe);
    engine::world::queueOrbitalTimeWarpDuration(world, deltaYears * (365.25 * 86400.0));
    while (world.pendingOrbitalWarpSeconds > 1.0e-6) {
        SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        const std::uint32_t dispatchedSteps = engine.dispatchOrbitalTimeWarpBudget(cmd, world, 0.0, 256U);
        SDL_SubmitGPUCommandBuffer(cmd);
        if (dispatchedSteps == 0U) {
            break;
        }
    }
    SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
}

} // namespace

bool verifyInteriorThermalEngineAndCrustGrowth93(const render::device::GraphicsDevice& graphicsDevice) {
    if (!verifyIndependentRadiogenicHeating(graphicsDevice)) {
        return false;
    }
    if (!verifyIsostaticReliefBounds(graphicsDevice)) {
        return false;
    }

    using namespace derivean::simulation;
    constexpr double kYearSeconds = 365.25 * 86400.0;

    // 1. Slice 4.1 (#93): Homogeneous conductive GPU 48-bit 5-term energy closure & analytic radiogenic accounting
    //    across 60 Hz live steps, +1y, +10y, and +100y (monotonic conductive flux decay as crust thickens).
    {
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
            gpuEngine.dispatchRadiativeTimeJump(cmd, gpuWorld, kYearSeconds);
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
            gpuEngine.dispatchRadiativeTimeJump(cmd, gpuWorld, 9.0 * kYearSeconds);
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
            gpuEngine.dispatchRadiativeTimeJump(cmd, gpuWorld, 90.0 * kYearSeconds);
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
            interior::computeIntervalRadiogenicSpecificEnergyJoulesPerKilogram(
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
    }

    // 2. GPU step invariance (1x +10y vs 10x +1y) & Orbital Time-Warp determinism (2 vs 8 steps/frame)
    //    across temperature, mantle delta-T, and crust thickness on all 40,962 SCVT cells.
    {
        auto buildDefaultWorld = []() {
            engine::world::SimulationWorldState w = engine::world::createInitialSimulationWorld(93ULL);
            w.isSimulationPaused = true;
            return w;
        };
        engine::world::SimulationWorldState singleWorld = buildDefaultWorld();
        engine::world::SimulationWorldState chunkedWorld = buildDefaultWorld();
        render::simulation::GpuSimulationEngine singleEngine, chunkedEngine;
        if (!singleEngine.initialize(graphicsDevice, singleWorld) ||
            !chunkedEngine.initialize(graphicsDevice, chunkedWorld)) {
            singleEngine.shutdown();
            chunkedEngine.shutdown();
            return false;
        }
        {
            SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            singleEngine.dispatchRadiativeTimeJump(cmd, singleWorld, 10.0 * kYearSeconds);
            SDL_SubmitGPUCommandBuffer(cmd);
        }
        for (int year = 0; year < 10; ++year) {
            SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            chunkedEngine.dispatchRadiativeTimeJump(cmd, chunkedWorld, kYearSeconds);
            SDL_SubmitGPUCommandBuffer(cmd);
        }
        SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
        const bool synced =
            singleEngine.syncCurrentPlanetStateBlocking(singleWorld) &&
            chunkedEngine.syncCurrentPlanetStateBlocking(chunkedWorld);
        singleEngine.shutdown();
        chunkedEngine.shutdown();
        if (!synced) {
            return false;
        }

        double maxTempDiff = 0.0;
        double maxMantleDiff = 0.0;
        double maxCrustDiff = 0.0;
        for (std::uint32_t i = 0U; i < singleWorld.planetGrid.totalCellCount; ++i) {
            maxTempDiff = std::max(
                maxTempDiff,
                std::abs(singleWorld.currentPlanetState.temperatureKelvin[i] -
                         chunkedWorld.currentPlanetState.temperatureKelvin[i])
            );
            maxMantleDiff = std::max(
                maxMantleDiff,
                std::abs(singleWorld.currentPlanetState.mantleTemperatureDeltaKelvin[i] -
                         chunkedWorld.currentPlanetState.mantleTemperatureDeltaKelvin[i])
            );
            maxCrustDiff = std::max(
                maxCrustDiff,
                std::abs(singleWorld.currentPlanetState.crustThicknessMeters[i] -
                         chunkedWorld.currentPlanetState.crustThicknessMeters[i])
            );
        }
        if (maxTempDiff > 1.0e-4 || maxMantleDiff > 1.0e-6 || maxCrustDiff > 1.0e-4) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#93 GPU 1x10y vs 10x1y): maxTempDiff=%.3e maxMantleDiff=%.3e maxCrustDiff=%.3e\n",
                maxTempDiff, maxMantleDiff, maxCrustDiff
            );
            return false;
        }
    }

    // 3. GPU insulated radiogenic-only deep-time jump (radiative cooling disabled, interior heat enabled).
    {
        engine::world::SimulationWorldState insulatedWorld = engine::world::createInitialSimulationWorld(93ULL);
        insulatedWorld.planetConfiguration.enableRadiativeCoolingToSpace = false;
        insulatedWorld.planetConfiguration.astronomyConfiguration.enableSolarInsolation = false;
        insulatedWorld.planetConfiguration.initialWaveAmplitudeMeters = 0.0;
        insulatedWorld.planetConfiguration.initialTemperatureAnomalyKelvin = 0.0;
        insulatedWorld.planetConfiguration.initialMeanTemperatureKelvin = 1200.0;
        insulatedWorld.planetConfiguration.interiorConfiguration.initialCrustThicknessMeters = 1000.0;
        insulatedWorld.initialPlanetState =
            planet::initializePlanetState(insulatedWorld.planetGrid, insulatedWorld.planetConfiguration);
        insulatedWorld.currentPlanetState = insulatedWorld.initialPlanetState;
        insulatedWorld.isSimulationPaused = true;

        render::simulation::GpuSimulationEngine insulatedEngine;
        if (!insulatedEngine.initialize(graphicsDevice, insulatedWorld)) {
            return false;
        }
        {
            SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            insulatedEngine.dispatchRadiativeTimeJump(cmd, insulatedWorld, 10.0 * kYearSeconds);
            SDL_SubmitGPUCommandBuffer(cmd);
            SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
        }
        const bool synced = insulatedEngine.syncCurrentPlanetStateBlocking(insulatedWorld);
        insulatedEngine.shutdown();
        if (!synced) {
            return false;
        }
        const auto& diag = insulatedWorld.latestPlanetDiagnostics;
        const double surfNormDrift = std::abs(computeSurfaceNormalizedBudgetResidual(insulatedWorld));
        const auto& insIntCfg = insulatedWorld.planetConfiguration.interiorConfiguration;
        const double insMantleMassKg =
            insulatedWorld.planetGrid.totalSurfaceAreaSquareMeters *
            insIntCfg.mantleReferenceDensityKilogramsPerCubicMeter *
            insIntCfg.mantleEffectiveThermalThicknessMeters;
        const double expectedRadJoules =
            insMantleMassKg *
            interior::computeIntervalRadiogenicSpecificEnergyJoulesPerKilogram(
                insIntCfg,
                insulatedWorld.planetConfiguration.astronomyConfiguration.initialEpochAgeSeconds,
                10.0 * kYearSeconds
            );
        const double radAnalyticRelErr =
            std::abs(diag.totalRadiogenicEnergyJoules - expectedRadJoules) / std::max(expectedRadJoules, 1.0);
        if (diag.meanTemperatureKelvin <= 1200.0 ||
            diag.totalRadiogenicEnergyJoules <= 0.0 ||
            diag.totalRadiatedEnergyJoules != 0.0 ||
            radAnalyticRelErr > 1.0e-3 ||
            std::abs(diag.relativeEnergyBudgetDrift) > 1.0e-10 ||
            surfNormDrift > 1.0e-7) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#93 GPU insulated radiogenic jump): T=%.4f K E_radGen=%.3e J (err=%.2e) E_space=%.3e J drift=%+.3e surfNorm=%.3e\n",
                diag.meanTemperatureKelvin,
                diag.totalRadiogenicEnergyJoules,
                radAnalyticRelErr,
                diag.totalRadiatedEnergyJoules,
                diag.relativeEnergyBudgetDrift,
                surfNormDrift
            );
            return false;
        }
    }

    // 4. Slice 4.2b (#106): GPU emergent 2-layer Rayleigh-Benard mantle convection, self-nucleating volcanic
    //    hotspots, conservative lateral diffusion, and emergent crustal remelting on 40,962 SCVT cells.
    {
        // 4a. Default planet +100y (zero seeded blobs at t=0): emergent volcanic hotspots on GPU.
        engine::world::SimulationWorldState plumeWorld = engine::world::createInitialSimulationWorld(94ULL);
        plumeWorld.isSimulationPaused = true;
        const auto initialDiagnostics = planet::computePlanetDiagnostics(
            plumeWorld.planetGrid, plumeWorld.planetConfiguration, plumeWorld.initialPlanetState
        );
        if (plumeWorld.planetConfiguration.interiorConfiguration.enableSeededPlumeFallback ||
            plumeWorld.planetConfiguration.interiorConfiguration.initialMantlePlumeCount != 0U ||
            initialDiagnostics.maximumUpperMantleTemperatureKelvin >=
                plumeWorld.planetConfiguration.interiorConfiguration.plumeHeatPipeThresholdTemperatureKelvin ||
            std::abs(initialDiagnostics.meanWholeMantleTemperatureKelvin -
                     plumeWorld.planetConfiguration.interiorConfiguration.initialMantlePotentialTemperatureKelvin) > 1.0e-11) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#106 t=0 zero-blob precondition): maxTm=%.1f meanTm=%.4f\n",
                initialDiagnostics.maximumUpperMantleTemperatureKelvin, initialDiagnostics.meanWholeMantleTemperatureKelvin
            );
            return false;
        }

        render::simulation::GpuSimulationEngine plumeEngine;
        if (!plumeEngine.initialize(graphicsDevice, plumeWorld)) {
            return false;
        }
        if (!plumeEngine.syncCurrentPlanetStateBlocking(plumeWorld)) {
            return false;
        }
        const auto& initialGpuDiagnostics = plumeWorld.latestPlanetDiagnostics;
        // The split-float upload preserves the seeded temperature extrema to well below one microkelvin.
        constexpr double initialTemperatureToleranceKelvin = 1.0e-6;
        const bool twoLayerTemperaturePassed =
            std::abs(initialGpuDiagnostics.minimumUpperMantleTemperatureKelvin -
                     initialDiagnostics.minimumUpperMantleTemperatureKelvin) < initialTemperatureToleranceKelvin &&
            std::abs(initialGpuDiagnostics.maximumUpperMantleTemperatureKelvin -
                     initialDiagnostics.maximumUpperMantleTemperatureKelvin) < initialTemperatureToleranceKelvin &&
            std::abs(initialGpuDiagnostics.meanWholeMantleTemperatureKelvin -
                     initialDiagnostics.meanWholeMantleTemperatureKelvin) < initialTemperatureToleranceKelvin &&
            initialGpuDiagnostics.minimumUpperMantleTemperatureKelvin <
                initialGpuDiagnostics.maximumUpperMantleTemperatureKelvin &&
            initialGpuDiagnostics.maximumUpperMantleTemperatureKelvin <
                initialGpuDiagnostics.meanWholeMantleTemperatureKelvin;
        if (!twoLayerTemperaturePassed) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#328 two-layer mantle): upper=%.6f..%.6f K, whole mean=%.6f K\n",
                initialGpuDiagnostics.minimumUpperMantleTemperatureKelvin,
                initialGpuDiagnostics.maximumUpperMantleTemperatureKelvin,
                initialGpuDiagnostics.meanWholeMantleTemperatureKelvin
            );
            return false;
        }
        advancePlanetOnlyWarpYears(graphicsDevice, plumeEngine, plumeWorld, 100.0);
        const bool synced = plumeEngine.syncCurrentPlanetStateBlocking(plumeWorld);
        plumeEngine.shutdown();
        if (!synced) {
            return false;
        }
        const auto& gpuDiag = plumeWorld.latestPlanetDiagnostics;
        const double surfNormDrift = std::abs(computeSurfaceNormalizedBudgetResidual(plumeWorld));
        const double mantleContrastKelvin =
            gpuDiag.maximumUpperMantleTemperatureKelvin - gpuDiag.minimumUpperMantleTemperatureKelvin;

        std::printf(
            "[test-gpu] #106 Slice 4.2b GPU (+100y emergent RB plumes): T_surf=%.1f..%.1f K | T_upper=%.1f..%.1f K (contrast=%.1f K) | crust=%.2f..%.2f m | budgetDrift=%+.2e\n",
            gpuDiag.minimumTemperatureKelvin, gpuDiag.maximumTemperatureKelvin,
            gpuDiag.minimumUpperMantleTemperatureKelvin, gpuDiag.maximumUpperMantleTemperatureKelvin,
            mantleContrastKelvin,
            gpuDiag.minimumCrustThicknessMeters, gpuDiag.maximumCrustThicknessMeters,
            gpuDiag.relativeEnergyBudgetDrift
        );
        if (gpuDiag.maximumTemperatureKelvin <= 1400.0 ||
            gpuDiag.minimumTemperatureKelvin >= 350.0 ||
            gpuDiag.minimumCrustThicknessMeters >= 5.0 ||
            gpuDiag.maximumCrustThicknessMeters <= 70.0 ||
            mantleContrastKelvin <= 200.0 ||
            std::abs(gpuDiag.relativeEnergyBudgetDrift) > 1.0e-10 ||
            surfNormDrift > 1.0e-7) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#106 GPU +100y emergent plumes): T=%.1f..%.1f crust=%.2f..%.2f contrast=%.1f drift=%+.3e\n",
                gpuDiag.minimumTemperatureKelvin, gpuDiag.maximumTemperatureKelvin,
                gpuDiag.minimumCrustThicknessMeters, gpuDiag.maximumCrustThicknessMeters,
                mantleContrastKelvin, gpuDiag.relativeEnergyBudgetDrift
            );
            return false;
        }
    }

    {
        // 4b. GPU pure conservative lateral upper-mantle diffusion on 40,962 SCVT cells (zero radiative/geothermal/RB leak).
        engine::world::SimulationWorldState diffWorld = engine::world::createInitialSimulationWorld(94ULL);
        diffWorld.planetConfiguration.enableRadiativeCoolingToSpace = false;
        diffWorld.planetConfiguration.astronomyConfiguration.enableSolarInsolation = false;
        diffWorld.planetConfiguration.interiorConfiguration.enableRadiogenicDecay = false;
        diffWorld.planetConfiguration.interiorConfiguration.crustThermalConductivityWattsPerMeterKelvin = 0.0;
        diffWorld.planetConfiguration.interiorConfiguration.plumeHeatPipeReferenceConductanceWattsPerSquareMeterKelvin = 0.0;
        diffWorld.planetConfiguration.interiorConfiguration.rayleighBenardPlumeConductanceWattsPerSquareMeterKelvin = 0.0;
        diffWorld.planetConfiguration.interiorConfiguration.upperMantleLateralDiffusivitySquareMetersPerSecond = 250.0;
        diffWorld.planetConfiguration.interiorConfiguration.lowerMantleLateralDiffusivitySquareMetersPerSecond = 0.0;
        diffWorld.planetConfiguration.interiorConfiguration.broadInhibitionDiffusivitySquareMetersPerSecond = 0.0;
        diffWorld.initialPlanetState =
            planet::initializePlanetState(diffWorld.planetGrid, diffWorld.planetConfiguration);
        diffWorld.currentPlanetState = diffWorld.initialPlanetState;
        diffWorld.isSimulationPaused = true;
        const auto beforeDiag =
            planet::computePlanetDiagnostics(diffWorld.planetGrid, diffWorld.planetConfiguration, diffWorld.initialPlanetState);
        const double spanBefore = beforeDiag.maximumUpperMantleTemperatureKelvin - beforeDiag.minimumUpperMantleTemperatureKelvin;

        render::simulation::GpuSimulationEngine diffEngine;
        if (!diffEngine.initialize(graphicsDevice, diffWorld)) {
            return false;
        }
        advancePlanetOnlyWarpYears(graphicsDevice, diffEngine, diffWorld, 100.0);
        const bool synced = diffEngine.syncCurrentPlanetStateBlocking(diffWorld);
        diffEngine.shutdown();
        if (!synced) {
            return false;
        }
        const auto& afterDiag = diffWorld.latestPlanetDiagnostics;
        const double spanAfter = afterDiag.maximumUpperMantleTemperatureKelvin - afterDiag.minimumUpperMantleTemperatureKelvin;
        const double mantleRelDrift =
            std::abs(afterDiag.totalMantleEnergyDeltaJoules) / diffWorld.initialPlanetState.initialTotalMantleEnergyJoules;
        if (spanAfter >= spanBefore * 0.99 ||
            afterDiag.minimumUpperMantleTemperatureKelvin <= beforeDiag.minimumUpperMantleTemperatureKelvin ||
            afterDiag.maximumUpperMantleTemperatureKelvin >= beforeDiag.maximumUpperMantleTemperatureKelvin ||
            mantleRelDrift > 1.0e-10) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#106 GPU lateral diffusion): span=%.3f->%.3f K mantleDrift=%.3e\n",
                spanBefore, spanAfter, mantleRelDrift
            );
            return false;
        }
    }

    {
        // 4c. GPU emergent Rayleigh-Benard plumes (zero Gaussian blobs) remelt solidified 1100 K, 20 m Peridotite crust.
        engine::world::SimulationWorldState remeltWorld = engine::world::createInitialSimulationWorld(94ULL);
        remeltWorld.planetConfiguration.initialWaveAmplitudeMeters = 0.0;
        remeltWorld.planetConfiguration.initialTemperatureAnomalyKelvin = 0.0;
        remeltWorld.planetConfiguration.initialMeanTemperatureKelvin = 1100.0;
        remeltWorld.planetConfiguration.interiorConfiguration.initialCrustThicknessMeters = 20.0;
        remeltWorld.initialPlanetState =
            planet::initializePlanetState(remeltWorld.planetGrid, remeltWorld.planetConfiguration);
        remeltWorld.currentPlanetState = remeltWorld.initialPlanetState;
        remeltWorld.isSimulationPaused = true;

        render::simulation::GpuSimulationEngine remeltEngine;
        if (!remeltEngine.initialize(graphicsDevice, remeltWorld)) {
            return false;
        }
        advancePlanetOnlyWarpYears(graphicsDevice, remeltEngine, remeltWorld, 100.0);
        const bool synced = remeltEngine.syncCurrentPlanetStateBlocking(remeltWorld);
        remeltEngine.shutdown();
        if (!synced) {
            return false;
        }
        bool foundRemelted = false;
        bool foundThickCold = false;
        const auto& st = remeltWorld.currentPlanetState;
        for (std::uint32_t i = 0U; i < remeltWorld.planetGrid.totalCellCount; ++i) {
            if (st.temperatureKelvin[i] > 1400.0 && st.solidFraction[i] < 0.99 && st.crustThicknessMeters[i] < 5.0) {
                foundRemelted = true;
            }
            if (st.temperatureKelvin[i] < 600.0 && st.solidFraction[i] >= 0.999 && st.crustThicknessMeters[i] > 50.0) {
                foundThickCold = true;
            }
        }
        const double surfNormDrift = std::abs(computeSurfaceNormalizedBudgetResidual(remeltWorld));
        if (!foundRemelted || !foundThickCold ||
            std::abs(remeltWorld.latestPlanetDiagnostics.relativeEnergyBudgetDrift) > 1.0e-10 ||
            surfNormDrift > 1.0e-7) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#106 GPU emergent remelt): remelted=%d thickCold=%d maxT=%.1f minCrust=%.2f drift=%+.3e\n",
                foundRemelted ? 1 : 0, foundThickCold ? 1 : 0,
                remeltWorld.latestPlanetDiagnostics.maximumTemperatureKelvin,
                remeltWorld.latestPlanetDiagnostics.minimumCrustThicknessMeters,
                remeltWorld.latestPlanetDiagnostics.relativeEnergyBudgetDrift
            );
            return false;
        }
    }

    // 5. Regression (#93 review): Liquid 280 K Water must NEVER melt silicate rock crust on GPU.
    {
        auto runWaterCrustCase = [&](double mantleTempKelvin, double& outCrustMeters, double& outWaterTempKelvin,
                                     double& outGeoFlux, double& outBudgetDrift) -> bool {
            engine::world::SimulationWorldState w = engine::world::createInitialSimulationWorld(93ULL);
            w.planetConfiguration.primaryFluidMaterial = material::MaterialIdentifier::Water;
            w.planetConfiguration.referenceFluidDepthMeters = 50.0;
            w.planetConfiguration.initialWaveAmplitudeMeters = 0.0;
            w.planetConfiguration.initialTemperatureAnomalyKelvin = 0.0;
            w.planetConfiguration.initialMeanTemperatureKelvin = 280.0;
            w.planetConfiguration.enableRadiativeCoolingToSpace = false;
            w.planetConfiguration.astronomyConfiguration.enableSolarInsolation = false;
            w.planetConfiguration.interiorConfiguration.enableRadiogenicDecay = false;
            w.planetConfiguration.interiorConfiguration.enableMantleConvectionAndPlumes = false;
            w.planetConfiguration.interiorConfiguration.initialMantlePotentialTemperatureKelvin = mantleTempKelvin;
            w.planetConfiguration.interiorConfiguration.initialCrustThicknessMeters = 20.0;
            w.initialPlanetState = planet::initializePlanetState(w.planetGrid, w.planetConfiguration);
            w.currentPlanetState = w.initialPlanetState;
            w.isSimulationPaused = true;

            render::simulation::GpuSimulationEngine eng;
            if (!eng.initialize(graphicsDevice, w)) {
                return false;
            }
            {
                SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
                eng.dispatchRadiativeTimeJump(cmd, w, 10.0 * kYearSeconds);
                SDL_SubmitGPUCommandBuffer(cmd);
                SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
            }
            const bool synced = eng.syncCurrentPlanetStateBlocking(w);
            eng.shutdown();
            if (!synced) {
                return false;
            }
            outCrustMeters = w.latestPlanetDiagnostics.meanCrustThicknessMeters;
            outWaterTempKelvin = w.latestPlanetDiagnostics.meanTemperatureKelvin;
            outGeoFlux = w.latestPlanetDiagnostics.meanBasalGeothermalFluxWattsPerSquareMeter;
            outBudgetDrift = w.latestPlanetDiagnostics.relativeEnergyBudgetDrift;
            return true;
        };

        double isoCrust = 0.0, isoTemp = 0.0, isoFlux = 0.0, isoDrift = 0.0;
        double hotCrust = 0.0, hotTemp = 0.0, hotFlux = 0.0, hotDrift = 0.0;
        if (!runWaterCrustCase(280.0, isoCrust, isoTemp, isoFlux, isoDrift) ||
            !runWaterCrustCase(2250.0, hotCrust, hotTemp, hotFlux, hotDrift)) {
            return false;
        }
        if (std::abs(isoCrust - 20.0) > 1.0e-4 ||
            std::abs(isoTemp - 280.0) > 1.0e-4 ||
            std::abs(isoFlux) > 1.0e-6 ||
            hotCrust <= 30.0 || hotCrust >= 35.0 ||
            hotTemp <= 280.0 ||
            std::abs(hotDrift) > 1.0e-10) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#93 review GPU Water crust): iso(crust=%.4f T=%.4f flux=%.3e) hot(crust=%.4f T=%.4f drift=%+.3e)\n",
                isoCrust, isoTemp, isoFlux, hotCrust, hotTemp, hotDrift
            );
            return false;
        }
    }

    // 6. Regression (#93 review): Crossing SCVT cell boundaries (A: 250 m crust -> B: 50 km crust) via nearby
    //    landing, evicted-journal replay, and walking reanchor must adopt cell B's authoritative geothermal flux.
    {
        const auto dirA = sphere::computeDirectionFromGeographicDegrees(0.0, 0.50);
        const auto dirB = sphere::computeDirectionFromGeographicDegrees(0.0, 0.55);

        auto buildTwoCrustWorld = [&](const math::Vector3Double& startDir) {
            engine::world::SimulationWorldState w = engine::world::createInitialSimulationWorld(93ULL);
            w.planetConfiguration.initialWaveAmplitudeMeters = 0.0;
            w.planetConfiguration.initialTemperatureAnomalyKelvin = 0.0;
            w.planetConfiguration.initialMeanTemperatureKelvin = 1200.0;
            w.planetConfiguration.referenceFluidDepthMeters = 2000.0;
            w.planetConfiguration.enableRadiativeCoolingToSpace = false;
            w.planetConfiguration.astronomyConfiguration.enableSolarInsolation = false;
            w.planetConfiguration.interiorConfiguration.enableRadiogenicDecay = false;
            w.planetConfiguration.interiorConfiguration.enableCrustalGrowth = false;
            w.planetConfiguration.interiorConfiguration.enableMantleConvectionAndPlumes = false;
            w.planetConfiguration.interiorConfiguration.initialMantlePotentialTemperatureKelvin = 2250.0;
            w.planetConfiguration.interiorConfiguration.initialCrustThicknessMeters = 250.0;
            w.initialPlanetState = planet::initializePlanetState(w.planetGrid, w.planetConfiguration);

            const std::uint32_t cellA = sphere::locateVoronoiCell(w.planetGrid, dirA);
            const std::uint32_t cellB = sphere::locateVoronoiCell(w.planetGrid, dirB);
            w.initialPlanetState.crustThicknessMeters[cellA] = 250.0;
            w.initialPlanetState.crustThicknessMeters[cellB] = 50000.0;
            w.currentPlanetState = w.initialPlanetState;
            w.surfaceAnchor = engine::voxel::buildSurfaceAnchorAtDirection(w.planetGrid, startDir);
            w.isSimulationPaused = true;
            engine::world::switchActiveViewMode(w, engine::camera::ViewMode::SurfaceVoxels);
            return w;
        };

        auto readCenterD0TempDelta = [&](render::simulation::GpuSimulationEngine& eng, double& outDeltaK) -> bool {
            std::vector<engine::gpu::GpuSurfaceCellState> states;
            if (!eng.downloadActiveSurfaceStates(states)) {
                return false;
            }
            const auto& c = states[flatSurfaceIndex(0U, 256U, 256U)];
            const double exactTheta =
                (static_cast<double>(c.depthTemperatureProduct) + static_cast<double>(c.depthTemperatureProductLow)) /
                std::max(static_cast<double>(c.fluidDepthMeters), 1.0e-3);
            outDeltaK = exactTheta - 1200.0;
            return true;
        };

        // Path 1: Direct start in B (50 km crust) + 1y jump.
        double directDeltaK = 0.0;
        {
            engine::world::SimulationWorldState directWorld = buildTwoCrustWorld(dirB);
            render::simulation::GpuSimulationEngine directEngine;
            if (!directEngine.initialize(graphicsDevice, directWorld)) {
                return false;
            }
            {
                SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
                directEngine.dispatchRadiativeTimeJump(cmd, directWorld, kYearSeconds);
                SDL_SubmitGPUCommandBuffer(cmd);
                SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
            }
            const bool ok = readCenterD0TempDelta(directEngine, directDeltaK);
            directEngine.shutdown();
            if (!ok) {
                return false;
            }
        }

        // Path 2: Start in A (250 m crust) -> nearby landing in B (50 km crust) -> +1y jump.
        double nearbyDeltaK = 0.0;
        {
            engine::world::SimulationWorldState nearbyWorld = buildTwoCrustWorld(dirA);
            render::simulation::GpuSimulationEngine nearbyEngine;
            if (!nearbyEngine.initialize(graphicsDevice, nearbyWorld)) {
                return false;
            }
            engine::world::switchActiveViewMode(nearbyWorld, engine::camera::ViewMode::OrbitalGlobe);
            engine::world::landAtPlanetDirection(nearbyWorld, dirB);
            nearbyEngine.preparePendingSurfaceTransition(nearbyWorld);
            {
                SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
                nearbyEngine.dispatchRadiativeTimeJump(cmd, nearbyWorld, kYearSeconds);
                SDL_SubmitGPUCommandBuffer(cmd);
                SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
            }
            const bool ok = readCenterD0TempDelta(nearbyEngine, nearbyDeltaK);
            nearbyEngine.shutdown();
            if (!ok) {
                return false;
            }
        }

        // Path 3: Start in A -> nearby landing in B -> visit 5 distant sites (evicting B from 4-slot LRU cache) ->
        //         +1y jump while away -> return to B (reconstructing from origin + RecordedSurfaceShift replay).
        double evictedReplayDeltaK = 0.0;
        {
            engine::world::SimulationWorldState replayWorld = buildTwoCrustWorld(dirA);
            render::simulation::GpuSimulationEngine replayEngine;
            if (!replayEngine.initialize(graphicsDevice, replayWorld)) {
                return false;
            }
            engine::world::switchActiveViewMode(replayWorld, engine::camera::ViewMode::OrbitalGlobe);
            engine::world::landAtPlanetDirection(replayWorld, dirB);
            replayEngine.preparePendingSurfaceTransition(replayWorld);

            const double evictionLongitudes[5] = {45.0, 95.0, 145.0, -145.0, -95.0};
            for (double lonDeg : evictionLongitudes) {
                engine::world::switchActiveViewMode(replayWorld, engine::camera::ViewMode::OrbitalGlobe);
                engine::world::landAtPlanetDirection(
                    replayWorld, sphere::computeDirectionFromGeographicDegrees(0.0, lonDeg)
                );
                replayEngine.preparePendingSurfaceTransition(replayWorld);
            }
            {
                SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
                replayEngine.dispatchRadiativeTimeJump(cmd, replayWorld, kYearSeconds);
                SDL_SubmitGPUCommandBuffer(cmd);
                SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
            }
            engine::world::switchActiveViewMode(replayWorld, engine::camera::ViewMode::OrbitalGlobe);
            engine::world::landAtPlanetDirection(replayWorld, dirB);
            replayEngine.preparePendingSurfaceTransition(replayWorld);
            int guard = 0;
            while (replayEngine.isSurfaceTransitionInProgress() && guard < 64) {
                SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
                replayEngine.dispatchFrameSimulation(
                    cmd, replayWorld, 0.0, glm::vec3{0.0f, 2.0f, 0.0f}, glm::vec3{0.0f, -1.0f, 0.0f}, false
                );
                SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(cmd);
                if (fence != nullptr) {
                    SDL_WaitForGPUFences(graphicsDevice.deviceHandle(), true, &fence, 1U);
                }
                replayEngine.trackSubmittedFence(fence, false);
                ++guard;
            }
            const bool ok = !replayEngine.isSurfaceTransitionInProgress() &&
                            readCenterD0TempDelta(replayEngine, evictedReplayDeltaK);
            replayEngine.shutdown();
            if (!ok) {
                std::fprintf(stderr, "[test-gpu] FAILED (#93 review Path 3 evictedReplay): guard=%d\n", guard);
                return false;
            }
        }

        // Path 4: Walking reanchor across the A -> B cell boundary, compared against direct landing at the exact walked anchor.
        double walkDeltaK = 0.0;
        double directAtWalkedAnchorDeltaK = 0.0;
        {
            // Find the exact east-west boundary between cellA and cellB on the equator by binary search.
            engine::world::SimulationWorldState probeWorld = buildTwoCrustWorld(dirA);
            const std::uint32_t cellA = sphere::locateVoronoiCell(probeWorld.planetGrid, dirA);
            const std::uint32_t cellB = sphere::locateVoronoiCell(probeWorld.planetGrid, dirB);
            double lonLow = 0.50;
            double lonHigh = 0.55;
            for (int iter = 0; iter < 30; ++iter) {
                const double lonMid = 0.5 * (lonLow + lonHigh);
                const std::uint32_t cellMid = sphere::locateVoronoiCell(
                    probeWorld.planetGrid, sphere::computeDirectionFromGeographicDegrees(0.0, lonMid)
                );
                if (cellMid == cellA) {
                    lonLow = lonMid;
                } else {
                    lonHigh = lonMid;
                }
            }
            // Start in cellA right beside the Voronoi boundary and walk 8 m across it into cellB.
            const auto boundaryAnchor = engine::voxel::buildSurfaceAnchorAtDirection(
                probeWorld.planetGrid, sphere::computeDirectionFromGeographicDegrees(0.0, lonLow)
            );
            const float walkStepEastMeters =
                (engine::voxel::advanceSurfaceAnchorByLocalMeters(
                     probeWorld.planetGrid, boundaryAnchor, 8.0, 0.0
                 ).hostingPlanetCellIndex == cellB)
                    ? 8.0f
                    : -8.0f;
            engine::world::SimulationWorldState walkWorld =
                buildTwoCrustWorld(boundaryAnchor.anchorDirection);
            if (walkWorld.surfaceAnchor.hostingPlanetCellIndex != cellA) {
                std::fprintf(
                    stderr,
                    "[test-gpu] FAILED (#93 review Path 4 start): got cell %u expected cellA=%u (cellB=%u lonLow=%.8f)\n",
                    walkWorld.surfaceAnchor.hostingPlanetCellIndex, cellA, cellB, lonLow
                );
                return false;
            }
            render::simulation::GpuSimulationEngine walkEngine;
            if (!walkEngine.initialize(graphicsDevice, walkWorld)) {
                return false;
            }
            engine::world::moveSurfaceCameraAndReanchor(walkWorld, walkStepEastMeters, 0.0f, 0.0f);
            if (walkWorld.surfaceAnchor.hostingPlanetCellIndex != cellB) {
                std::fprintf(
                    stderr,
                    "[test-gpu] FAILED (#93 review Path 4 walk): after 8m east got cell %u expected cellB=%u (cellA=%u lon=%.8f)\n",
                    walkWorld.surfaceAnchor.hostingPlanetCellIndex, cellB, cellA, walkWorld.surfaceAnchor.longitudeDegrees
                );
                walkEngine.shutdown();
                return false;
            }
            const math::Vector3Double walkedDirection = walkWorld.surfaceAnchor.anchorDirection;
            {
                SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
                walkEngine.dispatchFrameSimulation(
                    cmd, walkWorld, 0.0, glm::vec3{0.0f, 2.0f, 0.0f}, glm::vec3{0.0f, -1.0f, 0.0f}, false
                );
                SDL_SubmitGPUCommandBuffer(cmd);
                SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
            }
            {
                SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
                walkEngine.dispatchRadiativeTimeJump(cmd, walkWorld, kYearSeconds);
                SDL_SubmitGPUCommandBuffer(cmd);
                SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
            }
            const bool walkOk = readCenterD0TempDelta(walkEngine, walkDeltaK);
            walkEngine.shutdown();
            if (!walkOk) {
                return false;
            }

            engine::world::SimulationWorldState directWalkedWorld = buildTwoCrustWorld(walkedDirection);
            render::simulation::GpuSimulationEngine directWalkedEngine;
            if (!directWalkedEngine.initialize(graphicsDevice, directWalkedWorld)) {
                return false;
            }
            {
                SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
                directWalkedEngine.dispatchRadiativeTimeJump(cmd, directWalkedWorld, kYearSeconds);
                SDL_SubmitGPUCommandBuffer(cmd);
                SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
            }
            const bool directWalkedOk = readCenterD0TempDelta(directWalkedEngine, directAtWalkedAnchorDeltaK);
            directWalkedEngine.shutdown();
            if (!directWalkedOk) {
                return false;
            }
        }

        std::printf(
            "[test-gpu] #93 review boundary crossing (+1y): B(direct=+%.9f nearby=+%.9f evictedReplay=+%.9f K) | walked(direct=+%.9f walk=+%.9f K)\n",
            directDeltaK, nearbyDeltaK, evictedReplayDeltaK, directAtWalkedAnchorDeltaK, walkDeltaK
        );
        if (directDeltaK <= 1.0e-4 || directDeltaK >= 2.0e-3 ||
            std::abs(nearbyDeltaK - directDeltaK) > 1.0e-6 ||
            std::abs(evictedReplayDeltaK - directDeltaK) > 1.0e-6 ||
            std::abs(walkDeltaK - directAtWalkedAnchorDeltaK) > 1.0e-6) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#93 review boundary crossing): direct=%.9f nearby=%.9f replay=%.9f walk=%.9f directWalked=%.9f\n",
                directDeltaK, nearbyDeltaK, evictedReplayDeltaK, walkDeltaK, directAtWalkedAnchorDeltaK
            );
            return false;
        }
    }

    // 7. Regression (#106 / #94): Production orbital warp (seed 42, 40,962 cells, 8 macro-steps/frame, zero blobs)
    //    must organically self-nucleate and sustain localized partially molten (sf < 0.999), glowing (> 1400 K),
    //    thin-crust (< 5 m) volcanic hotspots across +100y / +500y / +2,000y (not a global magma flood: <= 15% molten)
    //    while cold regions thicken (> 300 m) with exact < 1e-9 energy closure.
    {
        engine::world::SimulationWorldState prodWorld = engine::world::createInitialSimulationWorld(42ULL);
        prodWorld.isSimulationPaused = true;
        engine::world::switchActiveViewMode(prodWorld, engine::camera::ViewMode::OrbitalGlobe);

        render::simulation::GpuSimulationEngine prodEngine;
        if (!prodEngine.initialize(graphicsDevice, prodWorld)) {
            return false;
        }

        const double targetYears[3] = {100.0, 500.0, 2000.0};
        double elapsedYears = 0.0;
        for (double targetYear : targetYears) {
            advancePlanetOnlyWarpYears(graphicsDevice, prodEngine, prodWorld, targetYear - elapsedYears);
            elapsedYears = targetYear;
            if (!prodEngine.syncCurrentPlanetStateBlocking(prodWorld)) {
                prodEngine.shutdown();
                return false;
            }
            const auto& st = prodWorld.currentPlanetState;
            const auto& diag = prodWorld.latestPlanetDiagnostics;
            const double surfNormDrift = std::abs(computeSurfaceNormalizedBudgetResidual(prodWorld));
            std::uint32_t moltenCount = 0U;
            std::uint32_t glowingCount = 0U;
            std::uint32_t thinHotspotCount = 0U;
            std::uint32_t coldSolidCount = 0U;
            for (std::uint32_t i = 0U; i < prodWorld.planetGrid.totalCellCount; ++i) {
                if (st.solidFraction[i] < 0.999) {
                    ++moltenCount;
                }
                if (st.temperatureKelvin[i] > 700.0) {
                    ++glowingCount;
                }
                if (st.temperatureKelvin[i] > 1400.0 && st.solidFraction[i] < 0.999 &&
                    st.crustThicknessMeters[i] < 5.0) {
                    ++thinHotspotCount;
                }
                if (st.temperatureKelvin[i] < 500.0 && st.solidFraction[i] >= 0.999 &&
                    st.crustThicknessMeters[i] > (targetYear >= 2000.0 ? 300.0 : 60.0)) {
                    ++coldSolidCount;
                }
            }
            const double moltenFraction =
                static_cast<double>(moltenCount) / static_cast<double>(prodWorld.planetGrid.totalCellCount);
            if (targetYear >= 2000.0) {
                std::printf(
                    "[test-gpu] #106 emergent multi-kyr GPU (seed 42 +%.0fy): T_surf=%.1f..%.1f K | crust=%.2f..%.1f m | hotspots=%u molten=%u(%.1f%%) glowing=%u | drift=%+.2e\n",
                    targetYear,
                    diag.minimumTemperatureKelvin, diag.maximumTemperatureKelvin,
                    diag.minimumCrustThicknessMeters, diag.maximumCrustThicknessMeters,
                    thinHotspotCount, moltenCount, 100.0 * moltenFraction, glowingCount,
                    diag.relativeEnergyBudgetDrift
                );
            }
            if (thinHotspotCount == 0U ||
                moltenCount == 0U ||
                moltenFraction > 0.15 ||
                glowingCount == 0U ||
                coldSolidCount < prodWorld.planetGrid.totalCellCount / 2U ||
                std::abs(diag.relativeEnergyBudgetDrift) > 1.0e-9 ||
                surfNormDrift > 1.0e-6) {
                std::fprintf(
                    stderr,
                    "[test-gpu] FAILED (#106 emergent multi-kyr GPU y=%.0f): hotspots=%u molten=%u(%.1f%%) coldSolid=%u/%u Ts=%.1f..%.1f crust=%.2f..%.1f drift=%+.3e\n",
                    targetYear,
                    thinHotspotCount, moltenCount, 100.0 * moltenFraction,
                    coldSolidCount, prodWorld.planetGrid.totalCellCount,
                    diag.minimumTemperatureKelvin, diag.maximumTemperatureKelvin,
                    diag.minimumCrustThicknessMeters, diag.maximumCrustThicknessMeters,
                    diag.relativeEnergyBudgetDrift
                );
                prodEngine.shutdown();
                return false;
            }
        }
        prodEngine.shutdown();
    }

    // 8. Regression (#94 review P1 #2): GPU basal crust erosion must stay continuous, monotonic,
    //    semigroup-consistent, and rate-bounded across both sides of the exact d_eq = 0 boundary on 1 canonical month.
    {
        constexpr double kMonthSeconds = kYearSeconds / 12.0;
        interior::PlanetInteriorConfiguration refCfg{};
        refCfg.upperMantleInitialTemperatureOffsetKelvin = 0.0;
        refCfg.initialMantlePerturbationRmsKelvin = 0.0;
        auto computeActiveEqMeters = [&](double mantleTempK) {
            interior::PlanetInteriorConfiguration evalCfg = refCfg;
            evalCfg.initialMantlePotentialTemperatureKelvin = mantleTempK;
            const double dT = std::max(mantleTempK - 1100.0, 1.0);
            const double bl = interior::computeEffectiveBoundaryLayerThicknessMeters(evalCfg, mantleTempK);
            const double qPipe =
                interior::computePlumeHeatPipeConductanceWattsPerSquareMeterKelvin(evalCfg, mantleTempK, 100.0) * dT;
            const double qConv =
                evalCfg.convectiveReferenceHeatFluxWattsPerSquareMeter *
                std::pow(dT / (evalCfg.convectiveReferenceTemperatureKelvin - 300.0), evalCfg.convectiveNusseltExponent);
            return (evalCfg.crustThermalConductivityWattsPerMeterKelvin * dT) / (qConv + qPipe) - bl;
        };
        double tLow = refCfg.plumeHeatPipeThresholdTemperatureKelvin;
        double tHigh = refCfg.plumeHeatPipeThresholdTemperatureKelvin + 80.0;
        for (int iter = 0; iter < 50; ++iter) {
            const double tMid = 0.5 * (tLow + tHigh);
            if (computeActiveEqMeters(tMid) > 0.0) {
                tLow = tMid;
            } else {
                tHigh = tMid;
            }
        }
        const double tBelow = tLow - 1.0e-3;
        const double tAbove = tHigh + 1.0e-3;

        auto runZeroEqBoundaryCase = [&](double mantleTempK, double& outGpuCrust) -> bool {
            engine::world::SimulationWorldState w = engine::world::createInitialSimulationWorld(94ULL);
            w.planetConfiguration.initialWaveAmplitudeMeters = 0.0;
            w.planetConfiguration.initialTemperatureAnomalyKelvin = 0.0;
            w.planetConfiguration.initialMeanTemperatureKelvin = 1100.0;
            w.planetConfiguration.enableRadiativeCoolingToSpace = false;
            w.planetConfiguration.astronomyConfiguration.enableSolarInsolation = false;
            w.planetConfiguration.interiorConfiguration.enableRadiogenicDecay = false;
            w.planetConfiguration.interiorConfiguration.upperMantleInitialTemperatureOffsetKelvin = 0.0;
            w.planetConfiguration.interiorConfiguration.initialMantlePerturbationRmsKelvin = 0.0;
            w.planetConfiguration.interiorConfiguration.rayleighBenardPlumeConductanceWattsPerSquareMeterKelvin = 0.0;
            w.planetConfiguration.interiorConfiguration.initialMantlePotentialTemperatureKelvin = mantleTempK;
            w.planetConfiguration.interiorConfiguration.initialCrustThicknessMeters = 100.0;
            w.initialPlanetState = planet::initializePlanetState(w.planetGrid, w.planetConfiguration);
            w.currentPlanetState = w.initialPlanetState;
            w.isSimulationPaused = true;

            render::simulation::GpuSimulationEngine eng;
            if (!eng.initialize(graphicsDevice, w)) {
                return false;
            }
            engine::world::switchActiveViewMode(w, engine::camera::ViewMode::OrbitalGlobe);
            engine::world::queueOrbitalTimeWarpDuration(w, kMonthSeconds);
            while (w.pendingOrbitalWarpSeconds > 1.0e-6) {
                SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
                eng.dispatchOrbitalTimeWarpBudget(cmd, w, 1.0 / 60.0, 8U);
                SDL_SubmitGPUCommandBuffer(cmd);
            }
            SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
            const bool synced = eng.syncCurrentPlanetStateBlocking(w);
            eng.shutdown();
            if (!synced) {
                return false;
            }
            outGpuCrust = w.currentPlanetState.crustThicknessMeters[0];
            return true;
        };

        double gpuBelow = 0.0;
        double gpuAbove = 0.0;
        if (!runZeroEqBoundaryCase(tBelow, gpuBelow) ||
            !runZeroEqBoundaryCase(tAbove, gpuAbove)) {
            return false;
        }
        std::printf(
            "[test-gpu] #94 review d_eq=0 boundary (1mo, 100m): T=%.4f K (GPU=%.5f m) | T=%.4f K (GPU=%.5f m)\n",
            tBelow, gpuBelow, tAbove, gpuAbove
        );
        if (gpuBelow <= 99.0 || gpuBelow >= 100.0 ||
            gpuAbove <= 99.0 || gpuAbove >= 100.0 ||
            gpuAbove > gpuBelow + 1.0e-4 ||
            std::abs(gpuBelow - gpuAbove) > 1.0e-2) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#94 review d_eq=0 boundary): below(GPU=%.5f) above(GPU=%.5f)\n",
                gpuBelow, gpuAbove
            );
            return false;
        }
    }

    // 9. Regression (#93 follow-up review): Two surface anchors 4 m on opposite sides of a steep SCVT
    //    hotspot Voronoi boundary (seed 42, +100y orbital warp on Metal) must receive continuously
    //    interpolated geothermal heat flux rather than a discontinuous cell-to-cell cliff.
    {
        engine::world::SimulationWorldState evolvedWorld = engine::world::createInitialSimulationWorld(42ULL);
        evolvedWorld.isSimulationPaused = true;
        engine::world::switchActiveViewMode(evolvedWorld, engine::camera::ViewMode::OrbitalGlobe);
        {
            render::simulation::GpuSimulationEngine evoEngine;
            if (!evoEngine.initialize(graphicsDevice, evolvedWorld)) {
                return false;
            }
            engine::world::queueOrbitalTimeWarpDuration(evolvedWorld, 100.0 * kYearSeconds);
            while (evolvedWorld.pendingOrbitalWarpSeconds > 1.0e-6) {
                SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
                evoEngine.dispatchOrbitalTimeWarpBudget(cmd, evolvedWorld, 1.0 / 60.0, 8U);
                SDL_SubmitGPUCommandBuffer(cmd);
            }
            SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
            const bool synced = evoEngine.syncCurrentPlanetStateBlocking(evolvedWorld);
            evoEngine.shutdown();
            if (!synced) {
                return false;
            }
        }

        // Locate the Voronoi edge with the largest cell-to-cell geothermal flux contrast on the +100y globe.
        const auto& grid = evolvedWorld.planetGrid;
        const auto& st = evolvedWorld.currentPlanetState;
        const auto& intCfg = evolvedWorld.planetConfiguration.interiorConfiguration;
        std::uint32_t steepCell0 = 0U;
        std::uint32_t steepCell1 = 0U;
        double maxRawFluxContrast = 0.0;
        for (const auto& edge : grid.edges) {
            const double q0 = st.basalGeothermalFluxWattsPerSquareMeter[edge.firstCellIndex];
            const double q1 = st.basalGeothermalFluxWattsPerSquareMeter[edge.secondCellIndex];
            const double contrast = std::abs(q0 - q1);
            if (contrast > maxRawFluxContrast && q0 > 1.0e3 && q1 > 1.0e3) {
                maxRawFluxContrast = contrast;
                steepCell0 = edge.firstCellIndex;
                steepCell1 = edge.secondCellIndex;
            }
        }

        const math::Vector3Double dir0 = grid.cellDirections[steepCell0];
        const math::Vector3Double dir1 = grid.cellDirections[steepCell1];
        const math::Vector3Double midpointDir = math::normalizeVector(math::addVectors(dir0, dir1));
        const math::Vector3Double axisDir = math::normalizeVector(math::subtractVectors(dir1, dir0));
        const double offsetRadians = 4.0 / evolvedWorld.planetConfiguration.planetRadiusMeters;
        const math::Vector3Double side0Dir =
            math::normalizeVector(math::subtractVectors(midpointDir, math::scaleVector(axisDir, offsetRadians)));
        const math::Vector3Double side1Dir =
            math::normalizeVector(math::addVectors(midpointDir, math::scaleVector(axisDir, offsetRadians)));
        const std::uint32_t loc0 = sphere::locateVoronoiCell(grid, side0Dir);
        const std::uint32_t loc1 = sphere::locateVoronoiCell(grid, side1Dir);

        const auto sample0 = planet::samplePlanetContinuousAtDirection(grid, evolvedWorld.planetConfiguration, st, side0Dir);
        const auto sample1 = planet::samplePlanetContinuousAtDirection(grid, evolvedWorld.planetConfiguration, st, side1Dir);
        const double contFlux0 = interior::computeInstantaneousGeothermalFluxWattsPerSquareMeter(
            intCfg,
            intCfg.initialMantlePotentialTemperatureKelvin + sample0.mantleTemperatureDeltaKelvin,
            sample0.temperatureKelvin,
            sample0.crustThicknessMeters
        );
        const double contFlux1 = interior::computeInstantaneousGeothermalFluxWattsPerSquareMeter(
            intCfg,
            intCfg.initialMantlePotentialTemperatureKelvin + sample1.mantleTemperatureDeltaKelvin,
            sample1.temperatureKelvin,
            sample1.crustThicknessMeters
        );

        auto measureIsolatedLocalGeothermalGain = [&](const math::Vector3Double& anchorDir, double& outGainK) -> bool {
            engine::world::SimulationWorldState localWorld = engine::world::createInitialSimulationWorld(42ULL);
            localWorld.planetConfiguration = evolvedWorld.planetConfiguration;
            localWorld.planetConfiguration.enableRadiativeCoolingToSpace = false;
            localWorld.planetConfiguration.astronomyConfiguration.enableSolarInsolation = false;
            localWorld.planetConfiguration.interiorConfiguration.enableRadiogenicDecay = false;
            localWorld.planetConfiguration.initialWaveAmplitudeMeters = 0.0;
            localWorld.planetConfiguration.initialTemperatureAnomalyKelvin = 0.0;
            localWorld.initialPlanetState = evolvedWorld.currentPlanetState;
            localWorld.currentPlanetState = evolvedWorld.currentPlanetState;
            localWorld.elapsedSimulationSeconds = evolvedWorld.elapsedSimulationSeconds;
            localWorld.surfaceAnchor = engine::voxel::buildSurfaceAnchorAtDirection(localWorld.planetGrid, anchorDir);
            localWorld.isSimulationPaused = true;
            engine::world::switchActiveViewMode(localWorld, engine::camera::ViewMode::SurfaceVoxels);

            render::simulation::GpuSimulationEngine localEngine;
            if (!localEngine.initialize(graphicsDevice, localWorld)) {
                return false;
            }
            std::vector<engine::gpu::GpuSurfaceCellState> beforeStates;
            if (!localEngine.downloadActiveSurfaceStates(beforeStates)) {
                localEngine.shutdown();
                return false;
            }
            {
                SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
                localEngine.dispatchRadiativeTimeJump(cmd, localWorld, 1.0 / 60.0);
                SDL_SubmitGPUCommandBuffer(cmd);
                SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
            }
            std::vector<engine::gpu::GpuSurfaceCellState> afterStates;
            const bool ok = localEngine.downloadActiveSurfaceStates(afterStates);
            localEngine.shutdown();
            if (!ok) {
                return false;
            }
            const auto& b = beforeStates[flatSurfaceIndex(0U, 256U, 256U)];
            const auto& a = afterStates[flatSurfaceIndex(0U, 256U, 256U)];
            const double beforeTheta =
                (static_cast<double>(b.depthTemperatureProduct) + static_cast<double>(b.depthTemperatureProductLow)) /
                std::max(static_cast<double>(b.fluidDepthMeters), 1.0e-3);
            const double afterTheta =
                (static_cast<double>(a.depthTemperatureProduct) + static_cast<double>(a.depthTemperatureProductLow)) /
                std::max(static_cast<double>(a.fluidDepthMeters), 1.0e-3);
            outGainK = afterTheta - beforeTheta;
            return true;
        };

        double gain0K = 0.0;
        double gain1K = 0.0;
        if (!measureIsolatedLocalGeothermalGain(side0Dir, gain0K) ||
            !measureIsolatedLocalGeothermalGain(side1Dir, gain1K)) {
            return false;
        }
        const double relGainDiff =
            std::abs(gain0K - gain1K) / std::max(std::max(std::abs(gain0K), std::abs(gain1K)), 1.0e-15);

        std::printf(
            "[test-gpu] #93 follow-up ±4m boundary continuity (cells %u/%u, rawDiff=%.1f W/m^2): contFlux=%.1f vs %.1f W/m^2 (diff=%.2f W/m^2) | local 1/60s gain=%.4e vs %.4e K (rel=%.3e)\n",
            steepCell0, steepCell1, maxRawFluxContrast, contFlux0, contFlux1, std::abs(contFlux0 - contFlux1),
            gain0K, gain1K, relGainDiff
        );
        if (loc0 != steepCell0 || loc1 != steepCell1 ||
            maxRawFluxContrast < 5000.0 ||
            std::abs(contFlux0 - contFlux1) > 100.0 ||
            gain0K <= 0.0 || gain1K <= 0.0 ||
            relGainDiff > 5.0e-3) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#93 follow-up ±4m continuity): loc=%u/%u exp=%u/%u rawDiff=%.1f contDiff=%.2f gain=%.4e/%.4e rel=%.3e\n",
                loc0, loc1, steepCell0, steepCell1, maxRawFluxContrast, std::abs(contFlux0 - contFlux1),
                gain0K, gain1K, relGainDiff
            );
            return false;
        }
    }

    // 8. Regression (#106 review P1 & P2):
    //    (P1) True Rayleigh-Benard buoyancy vanishes on GPU at g = 0 and amplifies small 3.5 K perturbations
    //         into localized molten thin-crust hotspots on the full 40,962-cell sphere (+100y).
    //    (P2) 48-bit double-single broadUpperMantleDelta accumulates sub-ULP increments across 240 live 60 Hz
    //         steps after +100y (matching CPU >30,000 active cells instead of freezing at 0 on Metal).
    {
        constexpr double kSecondsPerYear = 365.25 * 86400.0;
        // (P1a) Zero-gravity GPU check: Ra_loc == 0 <= Ra_c -> 0 hotspots, maxT < 400 K.
        engine::world::SimulationWorldState zeroGWorld = engine::world::createInitialSimulationWorld(42ULL);
        zeroGWorld.planetConfiguration.surfaceGravityMetersPerSecondSquared = 0.0;
        zeroGWorld.initialPlanetState =
            derivean::simulation::planet::initializePlanetState(zeroGWorld.planetGrid, zeroGWorld.planetConfiguration);
        zeroGWorld.currentPlanetState = zeroGWorld.initialPlanetState;
        zeroGWorld.activeViewMode = engine::camera::ViewMode::OrbitalGlobe;
        render::simulation::GpuSimulationEngine zeroGEngine;
        if (!zeroGEngine.initialize(graphicsDevice, zeroGWorld)) {
            return false;
        }
        advancePlanetOnlyWarpYears(graphicsDevice, zeroGEngine, zeroGWorld, 100.0);
        if (!zeroGEngine.syncCurrentPlanetStateBlocking(zeroGWorld)) {
            zeroGEngine.shutdown();
            return false;
        }
        std::size_t zeroGHotspots = 0U;
        double zeroGMaxTemp = 0.0;
        for (std::size_t i = 0U; i < zeroGWorld.planetGrid.totalCellCount; ++i) {
            zeroGMaxTemp = std::max(zeroGMaxTemp, zeroGWorld.currentPlanetState.temperatureKelvin[i]);
            if (zeroGWorld.currentPlanetState.temperatureKelvin[i] > 1400.0) {
                ++zeroGHotspots;
            }
        }
        zeroGEngine.shutdown();

        // (P1b) Small sub-threshold perturbation (RMS = 3.5 K) on full 40,962-cell GPU planet (+100y).
        engine::world::SimulationWorldState smallPertWorld = engine::world::createInitialSimulationWorld(42ULL);
        smallPertWorld.planetConfiguration.interiorConfiguration.initialMantlePerturbationRmsKelvin = 3.5;
        smallPertWorld.initialPlanetState = derivean::simulation::planet::initializePlanetState(
            smallPertWorld.planetGrid, smallPertWorld.planetConfiguration
        );
        smallPertWorld.currentPlanetState = smallPertWorld.initialPlanetState;
        smallPertWorld.activeViewMode = engine::camera::ViewMode::OrbitalGlobe;
        render::simulation::GpuSimulationEngine smallPertEngine;
        if (!smallPertEngine.initialize(graphicsDevice, smallPertWorld)) {
            return false;
        }
        advancePlanetOnlyWarpYears(graphicsDevice, smallPertEngine, smallPertWorld, 100.0);
        if (!smallPertEngine.syncCurrentPlanetStateBlocking(smallPertWorld)) {
            smallPertEngine.shutdown();
            return false;
        }
        std::size_t smallPertHotspots = 0U;
        double smallPertMaxTemp = 0.0;
        double smallPertMinCrust = 1.0e30;
        double smallPertMaxCrust = 0.0;
        for (std::size_t i = 0U; i < smallPertWorld.planetGrid.totalCellCount; ++i) {
            const double t = smallPertWorld.currentPlanetState.temperatureKelvin[i];
            const double d = smallPertWorld.currentPlanetState.crustThicknessMeters[i];
            smallPertMaxTemp = std::max(smallPertMaxTemp, t);
            smallPertMinCrust = std::min(smallPertMinCrust, d);
            smallPertMaxCrust = std::max(smallPertMaxCrust, d);
            if (t > 1400.0 && smallPertWorld.currentPlanetState.solidFraction[i] < 0.999 && d < 5.0) {
                ++smallPertHotspots;
            }
        }
        smallPertEngine.shutdown();

        // (P2) 240 live 60 Hz steps after +100y on full 40,962-cell GPU planet: verify 48-bit broad inhibition
        //      evolves smoothly (>30,000 active cells) without freezing at 0 ULP on Metal while conserving energy.
        engine::world::SimulationWorldState liveWorld = engine::world::createInitialSimulationWorld(42ULL);
        liveWorld.activeViewMode = engine::camera::ViewMode::OrbitalGlobe;
        render::simulation::GpuSimulationEngine liveEngine;
        if (!liveEngine.initialize(graphicsDevice, liveWorld)) {
            return false;
        }
        advancePlanetOnlyWarpYears(graphicsDevice, liveEngine, liveWorld, 100.0);
        if (!liveEngine.syncCurrentPlanetStateBlocking(liveWorld)) {
            liveEngine.shutdown();
            return false;
        }
        const std::vector<double> broadBefore = liveWorld.currentPlanetState.broadUpperMantleDeltaKelvin;

        constexpr double kLiveStepSeconds = 1.0 / 60.0;
        constexpr int kLiveStepCount = 240;
        {
            SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            for (int step = 0; step < kLiveStepCount; ++step) {
                liveWorld.elapsedSimulationSeconds += kLiveStepSeconds;
                liveWorld.completedSimulationSteps += 1ULL;
                liveEngine.dispatchFrameSimulation(
                    cmd, liveWorld, kLiveStepSeconds,
                    glm::vec3{0.0f, 10.0f, 0.0f}, glm::vec3{0.0f, -1.0f, 0.0f}, false
                );
            }
            SDL_SubmitGPUCommandBuffer(cmd);
            SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
        }
        if (!liveEngine.syncCurrentPlanetStateBlocking(liveWorld)) {
            liveEngine.shutdown();
            return false;
        }
        liveEngine.shutdown();

        std::size_t gpuChangedBroadCells = 0U;
        double gpuMaxBroadDelta = 0.0;
        for (std::size_t i = 0U; i < liveWorld.planetGrid.totalCellCount; ++i) {
            const double gpuDiff =
                std::abs(liveWorld.currentPlanetState.broadUpperMantleDeltaKelvin[i] - broadBefore[i]);
            if (gpuDiff > 0.0) {
                ++gpuChangedBroadCells;
            }
            gpuMaxBroadDelta = std::max(gpuMaxBroadDelta, gpuDiff);
        }

        const bool p1Passed =
            (zeroGHotspots == 0U) &&
            (zeroGMaxTemp < 400.0) &&
            (smallPertHotspots >= 1U) &&
            (smallPertMaxTemp > 1400.0) &&
            (smallPertMinCrust < 5.0) &&
            (smallPertMaxCrust > 70.0);
        const bool p2Passed =
            (gpuChangedBroadCells > 30000U) &&
            (gpuMaxBroadDelta > 1.0e-10) &&
            (gpuMaxBroadDelta < 1.0) &&
            (std::abs(liveWorld.latestPlanetDiagnostics.relativeEnergyBudgetDrift) < 1.0e-9);

        std::printf(
            "[test-gpu] #106 review P1&P2: zeroG(hot=%zu maxT=%.1f K) | rms3.5K(hot=%zu maxT=%.1f K crust=%.2f..%.2f m) | 240x60Hz broad(gpu=%zu max=%.2e K drift=%+.2e)\n",
            zeroGHotspots, zeroGMaxTemp,
            smallPertHotspots, smallPertMaxTemp, smallPertMinCrust, smallPertMaxCrust,
            gpuChangedBroadCells, gpuMaxBroadDelta, liveWorld.latestPlanetDiagnostics.relativeEnergyBudgetDrift
        );
        if (!p1Passed || !p2Passed) {
            std::fprintf(stderr, "[test-gpu] FAILED (#106 review P1=%s P2=%s)\n", p1Passed ? "PASS" : "FAIL", p2Passed ? "PASS" : "FAIL");
            return false;
        }
    }

    // 8. Slice 4.3 (#95): GPU 3-layer separation, Peridotite->Basalt->Granite differentiation,
    //    crust age vs resurfacing, Airy + thermal isostatic topography (+100y / +2000y),
    //    multi-kyr mountains/basins propagating identically into landed D0-D3 surface voxels,
    //    and same-seed Exp A vs A+B vs A+B+Isostasy toggle verification.
    {
        engine::world::SimulationWorldState gpuWorld = engine::world::createInitialSimulationWorld(42ULL);

        render::simulation::GpuSimulationEngine gpuEngine;
        if (!gpuEngine.initialize(graphicsDevice, gpuWorld)) {
            return false;
        }

        // Jump +100y on GPU and verify Slice 4.3 conservation and physical invariants.
        advancePlanetOnlyWarpYears(graphicsDevice, gpuEngine, gpuWorld, 100.0);
        if (!gpuEngine.syncCurrentPlanetStateBlocking(gpuWorld)) {
            gpuEngine.shutdown();
            return false;
        }
        const auto diag100y = gpuWorld.latestPlanetDiagnostics;
        const double relief100y = diag100y.maximumBedrockElevationMeters - diag100y.minimumBedrockElevationMeters;

        // Advance to +2000y on GPU to verify emergent Granite proto-highlands, Basalt shields, and km-scale relief.
        advancePlanetOnlyWarpYears(graphicsDevice, gpuEngine, gpuWorld, 1900.0);
        if (!gpuEngine.syncCurrentPlanetStateBlocking(gpuWorld)) {
            gpuEngine.shutdown();
            return false;
        }
        const auto diag2000y = gpuWorld.latestPlanetDiagnostics;
        const double relief2000y = diag2000y.maximumBedrockElevationMeters - diag2000y.minimumBedrockElevationMeters;

        std::uint32_t highlandCell = 0U;
        std::uint32_t basinCell = 0U;
        std::uint32_t graniteCell = UINT32_MAX;
        std::uint32_t basaltCell = UINT32_MAX;
        double maxBedrockVal = -1.0e30;
        double minBedrockVal = 1.0e30;
        std::size_t basaltCount = 0U;
        std::size_t graniteCount = 0U;
        std::size_t distinctLithCount = 0U;
        double minAsthVis = 1.0e9;
        double maxAsthVis = -1.0e9;
        for (std::uint32_t i = 0U; i < gpuWorld.planetGrid.totalCellCount; ++i) {
            const double b = gpuWorld.currentPlanetState.bedrockElevationMeters[i];
            if (b > maxBedrockVal) {
                maxBedrockVal = b;
                highlandCell = i;
            }
            if (b < minBedrockVal) {
                minBedrockVal = b;
                basinCell = i;
            }
            if (gpuWorld.currentPlanetState.cellMaterialIdentifiers[i] == material::MaterialIdentifier::Basalt) {
                ++basaltCount;
                if (basaltCell == UINT32_MAX && gpuWorld.currentPlanetState.solidFraction[i] >= 0.999) {
                    basaltCell = i;
                }
            } else if (gpuWorld.currentPlanetState.cellMaterialIdentifiers[i] == material::MaterialIdentifier::Granite) {
                ++graniteCount;
                if (graniteCell == UINT32_MAX && gpuWorld.currentPlanetState.solidFraction[i] >= 0.999) {
                    graniteCell = i;
                }
            }
            if (gpuWorld.currentPlanetState.lithosphereThicknessMeters[i] >
                gpuWorld.currentPlanetState.chemicalCrustThicknessMeters[i] + 10.0) {
                ++distinctLithCount;
            }
            minAsthVis = std::min(minAsthVis, gpuWorld.currentPlanetState.asthenosphereLog10ViscosityPascalSeconds[i]);
            maxAsthVis = std::max(maxAsthVis, gpuWorld.currentPlanetState.asthenosphereLog10ViscosityPascalSeconds[i]);
        }

        // Land on the emergent Airy highland/basin AND differentiated Granite/Basalt cells:
        // verify D0-D3 centers, GPU crosshair probe, and post-reanchor shifted/stepped D0 all preserve exact lithology (#95 Finding 1).
        const auto landAndInspectCell = [&](
            std::uint32_t targetCell,
            double& outBedrock,
            std::uint32_t outDomainSlots[4],
            std::uint32_t& outProbeSlot,
            std::uint32_t& outPostShiftSlot
        ) -> bool {
            const auto dir = gpuWorld.planetGrid.cellDirections[targetCell];
            engine::world::switchActiveViewMode(gpuWorld, engine::camera::ViewMode::OrbitalGlobe);
            engine::world::landAtPlanetDirection(gpuWorld, dir);
            gpuEngine.preparePendingSurfaceTransition(gpuWorld);
            std::vector<engine::gpu::GpuSurfaceCellState> states;
            if (!gpuEngine.downloadActiveSurfaceStates(states)) {
                return false;
            }
            outBedrock = static_cast<double>(states[flatSurfaceIndex(0U, 256U, 256U)].bedrockElevationMeters);
            for (std::uint32_t d = 0U; d < 4U; ++d) {
                outDomainSlots[d] = static_cast<std::uint32_t>(
                    std::lround(states[flatSurfaceIndex(d, 256U, 256U)].gpuMaterialIndex)
                );
            }
            // Run GPU crosshair probe + 8 m walking reanchor shift + live step and confirm lithology stays intact.
            const float probeAlt = static_cast<float>(outBedrock + 200.0);
            {
                SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
                gpuEngine.dispatchFrameSimulation(
                    cmd, gpuWorld, 1.0 / 60.0, glm::vec3{0.0f, probeAlt, 0.0f}, glm::vec3{0.0f, -1.0f, 0.0f}, false
                );
                SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(cmd);
                gpuEngine.trackSubmittedFence(fence, false);
                gpuEngine.pollCompletedReadbacks(gpuWorld, true);
            }
            outProbeSlot = static_cast<std::uint32_t>(std::lround(gpuEngine.latestProbeResult().gpuMaterialIndex));

            engine::world::moveSurfaceCameraAndReanchor(gpuWorld, 16.0f, 0.0f, 0.0f);
            {
                SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
                gpuEngine.dispatchFrameSimulation(
                    cmd, gpuWorld, 1.0 / 60.0, glm::vec3{0.0f, probeAlt, 0.0f}, glm::vec3{0.0f, -1.0f, 0.0f}, false
                );
                SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(cmd);
                gpuEngine.trackSubmittedFence(fence, false);
                gpuEngine.pollCompletedReadbacks(gpuWorld, true);
            }
            if (!gpuEngine.downloadActiveSurfaceStates(states)) {
                return false;
            }
            outPostShiftSlot = static_cast<std::uint32_t>(
                std::lround(states[flatSurfaceIndex(0U, 256U, 256U)].gpuMaterialIndex)
            );
            return true;
        };
        double highlandD0Bedrock = 0.0;
        double basinD0Bedrock = 0.0;
        double graniteD0Bedrock = 0.0;
        double basaltD0Bedrock = 0.0;
        std::uint32_t tmpSlots[4]{}, graniteSlots[4]{}, basaltSlots[4]{};
        std::uint32_t tmpProbe = 0U, tmpShift = 0U;
        std::uint32_t graniteProbe = 0U, graniteShift = 0U;
        std::uint32_t basaltProbe = 0U, basaltShift = 0U;
        const bool landedOk =
            landAndInspectCell(highlandCell, highlandD0Bedrock, tmpSlots, tmpProbe, tmpShift) &&
            landAndInspectCell(basinCell, basinD0Bedrock, tmpSlots, tmpProbe, tmpShift) &&
            (graniteCell != UINT32_MAX) &&
            landAndInspectCell(graniteCell, graniteD0Bedrock, graniteSlots, graniteProbe, graniteShift) &&
            (basaltCell != UINT32_MAX) &&
            landAndInspectCell(basaltCell, basaltD0Bedrock, basaltSlots, basaltProbe, basaltShift);
        gpuEngine.shutdown();

        const std::uint32_t expectedGraniteSlot =
            material::computeGpuMaterialTableIndex(material::MaterialIdentifier::Granite);
        const std::uint32_t expectedBasaltSlot =
            material::computeGpuMaterialTableIndex(material::MaterialIdentifier::Basalt);
        const bool lithologyPreservedOnLanding =
            landedOk &&
            (graniteSlots[0] == expectedGraniteSlot && graniteSlots[1] == expectedGraniteSlot &&
             graniteSlots[2] == expectedGraniteSlot && graniteSlots[3] == expectedGraniteSlot &&
             graniteProbe == expectedGraniteSlot && graniteShift == expectedGraniteSlot) &&
            (basaltSlots[0] == expectedBasaltSlot && basaltSlots[1] == expectedBasaltSlot &&
             basaltSlots[2] == expectedBasaltSlot && basaltSlots[3] == expectedBasaltSlot &&
             basaltProbe == expectedBasaltSlot && basaltShift == expectedBasaltSlot);

        // Same-seed A/B toggle check on Metal GPU (#95 Finding 3): Exp A+B (isostasy OFF) must remain flat (0 m)
        // in BOTH planetary state AND landed local D0-D3 bedrock!
        engine::world::SimulationWorldState abWorld = engine::world::createInitialSimulationWorld(42ULL);
        planet::applyPlanetPhysicsToggles(abWorld.planetConfiguration, planet::PlanetPhysicsToggles{true, true, false, false});
        abWorld.initialPlanetState = planet::initializePlanetState(abWorld.planetGrid, abWorld.planetConfiguration);
        abWorld.currentPlanetState = abWorld.initialPlanetState;
        render::simulation::GpuSimulationEngine abEngine;
        if (!abEngine.initialize(graphicsDevice, abWorld)) {
            return false;
        }
        advancePlanetOnlyWarpYears(graphicsDevice, abEngine, abWorld, 100.0);
        if (!abEngine.syncCurrentPlanetStateBlocking(abWorld)) {
            abEngine.shutdown();
            return false;
        }
        const double abRelief =
            abWorld.latestPlanetDiagnostics.maximumBedrockElevationMeters -
            abWorld.latestPlanetDiagnostics.minimumBedrockElevationMeters;
        engine::world::switchActiveViewMode(abWorld, engine::camera::ViewMode::OrbitalGlobe);
        engine::world::landAtPlanetDirection(abWorld, abWorld.planetGrid.cellDirections[13032U % abWorld.planetGrid.totalCellCount]);
        abEngine.preparePendingSurfaceTransition(abWorld);
        std::vector<engine::gpu::GpuSurfaceCellState> abSurfaceStates;
        const bool abDownloaded = abEngine.downloadActiveSurfaceStates(abSurfaceStates);
        double abSurfaceMaxAbsBedrock = 0.0;
        if (abDownloaded) {
            for (std::uint32_t d = 0U; d < 4U; ++d) {
                for (std::uint32_t n = 0U; n < 512U; n += 16U) {
                    for (std::uint32_t e = 0U; e < 512U; e += 16U) {
                        abSurfaceMaxAbsBedrock = std::max(
                            abSurfaceMaxAbsBedrock,
                            std::abs(static_cast<double>(abSurfaceStates[flatSurfaceIndex(d, e, n)].bedrockElevationMeters))
                        );
                    }
                }
            }
        }
        abEngine.shutdown();

        // Same-seed Exp A (cooling only, plumes & isostasy OFF) check on GPU: zero plumes and zero bedrock relief.
        engine::world::SimulationWorldState expAWorld = engine::world::createInitialSimulationWorld(42ULL);
        planet::applyPlanetPhysicsToggles(expAWorld.planetConfiguration, planet::PlanetPhysicsToggles{true, false, false, false});
        expAWorld.initialPlanetState = planet::initializePlanetState(expAWorld.planetGrid, expAWorld.planetConfiguration);
        expAWorld.currentPlanetState = expAWorld.initialPlanetState;
        render::simulation::GpuSimulationEngine expAEngine;
        if (!expAEngine.initialize(graphicsDevice, expAWorld)) {
            return false;
        }
        advancePlanetOnlyWarpYears(graphicsDevice, expAEngine, expAWorld, 100.0);
        const bool expASynced = expAEngine.syncCurrentPlanetStateBlocking(expAWorld);
        expAEngine.shutdown();
        const double expARelief =
            expAWorld.latestPlanetDiagnostics.maximumBedrockElevationMeters -
            expAWorld.latestPlanetDiagnostics.minimumBedrockElevationMeters;
        const bool expAFrozenAndFlat =
            expASynced &&
            (expAWorld.latestPlanetDiagnostics.maximumTemperatureKelvin < 400.0) &&
            (expARelief < 1.0e-5);

        const bool slice43GpuPassed =
            lithologyPreservedOnLanding &&
            abDownloaded &&
            expAFrozenAndFlat &&
            (relief100y > 900.0) &&
            (relief2000y > 1800.0) &&
            (diag100y.maximumChemicalCrustThicknessMeters <= 35000.01) &&
            (diag2000y.maximumChemicalCrustThicknessMeters > 4000.0) &&
            (diag2000y.maximumChemicalCrustThicknessMeters <= 35000.01) &&
            (diag2000y.maximumCrustFelsicFraction >= 0.70) &&
            (basaltCount >= 1U && graniteCount >= 1U) &&
            (distinctLithCount > gpuWorld.planetGrid.totalCellCount / 4U) &&
            (minAsthVis >= 18.0 && maxAsthVis <= 25.0 && (maxAsthVis - minAsthVis) > 0.5) &&
            ((highlandD0Bedrock - basinD0Bedrock) > 1500.0) &&
            (abRelief < 1.0e-5) &&
            (abSurfaceMaxAbsBedrock < 1.0e-5) &&
            (std::abs(diag100y.relativeCrustMantleMassDrift) < 1.0e-6) &&
            (std::abs(diag2000y.relativeCrustMantleMassDrift) < 1.0e-6) &&
            (std::abs(diag100y.relativeEnergyBudgetDrift) < 1.0e-9) &&
            (std::abs(diag2000y.relativeEnergyBudgetDrift) < 1.0e-9);

        std::printf(
            "[test-gpu] #95 Slice 4.3 GPU (+100y/+2000y): relief=%.1f/%.1f m | maxChem=%.1f m fMax=%.3f | "
            "D0(high=%.1f vs basin=%.1f m) | landLith(G=%u/%u/%u/%u p=%u s=%u B=%u/%u/%u/%u p=%u s=%u) | basalt=%zu granite=%zu | ExpA(maxT=%.1f r=%.4f) A+B(p=%.4f s=%.4f m) | massDrift=%.2e drift=%.2e\n",
            relief100y, relief2000y, diag2000y.maximumChemicalCrustThicknessMeters, diag2000y.maximumCrustFelsicFraction,
            highlandD0Bedrock, basinD0Bedrock,
            graniteSlots[0], graniteSlots[1], graniteSlots[2], graniteSlots[3], graniteProbe, graniteShift,
            basaltSlots[0], basaltSlots[1], basaltSlots[2], basaltSlots[3], basaltProbe, basaltShift,
            basaltCount, graniteCount,
            expAWorld.latestPlanetDiagnostics.maximumTemperatureKelvin, expARelief,
            abRelief, abSurfaceMaxAbsBedrock,
            diag2000y.relativeCrustMantleMassDrift, diag2000y.relativeEnergyBudgetDrift
        );
        if (!slice43GpuPassed) {
            std::fprintf(stderr, "[test-gpu] FAILED (#95 Slice 4.3 GPU contract)\n");
            return false;
        }
    }

    // 10. Regression (#95 & #112 direct GPU crust mass/volume cap & felsic remelt + re-extraction contract):
    //     Cell 0: 34,900 m @ f=0.85 solid column across 2 consecutive GPU steps (must cap <= 35,000 m with zero total & felsic mass loss).
    //     Cell 1: pre-existing over-cap 37,361.49 m @ f=0.85 column across 2 consecutive GPU steps (zero mass loss, preserved thickness).
    //     Cell 2: 6,000 m @ f=0.75 hot molten surface column: Step 1 remelts & returns felsic mass to mantle; Step 2 cools & re-extracts
    //             from the enriched mantle while conserving both total silicate mass and felsic component mass.
    {
        engine::world::SimulationWorldState capWorld = engine::world::createInitialSimulationWorld(95ULL);
        capWorld.planetConfiguration.enableRadiativeCoolingToSpace = true;
        capWorld.planetConfiguration.astronomyConfiguration.enableSolarInsolation = false;
        capWorld.planetConfiguration.interiorConfiguration.enableInteriorGeothermalHeat = true;
        capWorld.planetConfiguration.interiorConfiguration.enableDifferentiationAndIsostasy = true;
        capWorld.initialPlanetState = planet::initializePlanetState(capWorld.planetGrid, capWorld.planetConfiguration);

        const auto& cfg = capWorld.planetConfiguration.interiorConfiguration;
        const auto primaryMat = capWorld.initialPlanetState.primaryFluidMaterial;
        const double upperRefTemp = interior::computeUpperMantleInitialReferenceTemperatureKelvin(cfg);
        const double upperDeltaHotPlume = 2050.0 - cfg.initialMantlePotentialTemperatureKelvin;
        const double upperDelta1850 = 1850.0 - cfg.initialMantlePotentialTemperatureKelvin;

        auto configureColumn = [&](std::uint32_t idx, double hM, double f, double surfTempK, double lidM, double mantleDelta) {
            const double rho = interior::computeCrustBulkDensityKilogramsPerCubicMeter(cfg, f);
            const double mCrust = hM * rho;
            const double mFels = mCrust * f;
            const double hFluid = capWorld.initialPlanetState.fluidDepthMeters[idx];
            const double theta = material::computeSpecificEnthalpyEquivalentKelvin(surfTempK, primaryMat);
            const auto eq = material::equilibratePhaseFromEnthalpy(theta, primaryMat);
            capWorld.initialPlanetState.depthTemperatureProduct[idx] = hFluid * theta;
            capWorld.initialPlanetState.temperatureKelvin[idx] = eq.temperatureKelvin;
            capWorld.initialPlanetState.solidFraction[idx] = eq.solidFraction;
            capWorld.initialPlanetState.crustThicknessMeters[idx] = lidM;
            capWorld.initialPlanetState.mantleTemperatureDeltaKelvin[idx] = mantleDelta;
            capWorld.initialPlanetState.chemicalCrustThicknessMeters[idx] = hM;
            capWorld.initialPlanetState.chemicalCrustMassKilogramsPerSquareMeter[idx] = mCrust;
            capWorld.initialPlanetState.mantleSourceMassDeltaKilogramsPerSquareMeter[idx] = -mCrust;
            capWorld.initialPlanetState.mantleFelsicMassDeltaKilogramsPerSquareMeter[idx] = -mFels;
            capWorld.initialPlanetState.crustFelsicFraction[idx] = f;
            capWorld.initialPlanetState.crustBulkDensityKilogramsPerCubicMeter[idx] = rho;
            capWorld.initialPlanetState.lithosphereThicknessMeters[idx] =
                interior::computeMechanicalLithosphereThicknessMeters(cfg, lidM, hM, eq.temperatureKelvin, upperRefTemp);
        };

        constexpr std::uint32_t kCellNearCap = 0U;
        constexpr std::uint32_t kCellOverCap = 5000U;
        constexpr std::uint32_t kCellRemelt = 10000U;
        constexpr std::uint32_t kCellHitCap = 15000U;
        configureColumn(kCellNearCap, 34900.0, 0.85, 400.0, 0.0, upperDeltaHotPlume);
        configureColumn(kCellOverCap, 37361.49, 0.85, 400.0, 0.0, upperDelta1850);
        configureColumn(kCellRemelt, 6000.0, 0.75, 2050.0, 0.0, upperDelta1850);
        configureColumn(kCellHitCap, 34995.0, 0.85, 400.0, 0.0, upperDelta1850);
        capWorld.currentPlanetState = capWorld.initialPlanetState;
        const double initialFelsicCell2 =
            capWorld.initialPlanetState.chemicalCrustMassKilogramsPerSquareMeter[kCellRemelt] * 0.75;

        render::simulation::GpuSimulationEngine capEngine;
        if (!capEngine.initialize(graphicsDevice, capWorld)) {
            return false;
        }

        // Step 1 (10d): Cell kCellRemelt actively remelts while molten above solidus and returns felsic mass to mantle.
        {
            SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            capEngine.dispatchRadiativeTimeJump(cmd, capWorld, 10.0 * 86400.0);
            SDL_SubmitGPUCommandBuffer(cmd);
            SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
            if (!capEngine.syncCurrentPlanetStateBlocking(capWorld)) {
                capEngine.shutdown();
                return false;
            }
        }
        const auto remeltSnapshot = capWorld.currentPlanetState;
        const double c2RemeltMassDrift =
            std::abs(remeltSnapshot.chemicalCrustMassKilogramsPerSquareMeter[kCellRemelt] +
                     remeltSnapshot.mantleSourceMassDeltaKilogramsPerSquareMeter[kCellRemelt]) /
            std::max(capWorld.initialPlanetState.chemicalCrustMassKilogramsPerSquareMeter[kCellRemelt], 1.0);
        const double c2RemeltFelsicDrift =
            std::abs(remeltSnapshot.chemicalCrustMassKilogramsPerSquareMeter[kCellRemelt] * remeltSnapshot.crustFelsicFraction[kCellRemelt] +
                     remeltSnapshot.mantleFelsicMassDeltaKilogramsPerSquareMeter[kCellRemelt]) /
            std::max(initialFelsicCell2, 1.0);
        const double c2FelsicReturned =
            remeltSnapshot.mantleFelsicMassDeltaKilogramsPerSquareMeter[kCellRemelt] -
            capWorld.initialPlanetState.mantleFelsicMassDeltaKilogramsPerSquareMeter[kCellRemelt];

        // Two consecutive multi-year GPU steps (+20y, +20y):
        // - kCellNearCap (34,900 m @ f=0.85) grows near-cap while staying <= 35,000 m with zero mass loss.
        // - kCellHitCap (34,995 m @ f=0.85, T_upper=1850 K <= reworking threshold) actively collides with the 35,000 m cap
        //   on Step 1 via primary lid extraction and stays clamped <= 35,000 m on Step 2 with zero mass loss.
        // - kCellOverCap (37,361.49 m @ f=0.85) stays over-cap with zero mass loss across both steps (#95, #112).
        double cell0HeightStep1 = 0.0;
        double cell0MassDriftStep1 = 0.0;
        double cell3HeightStep1 = 0.0;
        double cell3MassDriftStep1 = 0.0;
        for (int stepIdx = 0; stepIdx < 2; ++stepIdx) {
            SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            capEngine.dispatchRadiativeTimeJump(cmd, capWorld, 20.0 * kYearSeconds);
            SDL_SubmitGPUCommandBuffer(cmd);
            SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
            if (!capEngine.syncCurrentPlanetStateBlocking(capWorld)) {
                capEngine.shutdown();
                return false;
            }
            if (stepIdx == 0) {
                const auto& st = capWorld.currentPlanetState;
                cell0HeightStep1 = st.chemicalCrustThicknessMeters[kCellNearCap];
                cell0MassDriftStep1 =
                    std::abs(st.chemicalCrustMassKilogramsPerSquareMeter[kCellNearCap] + st.mantleSourceMassDeltaKilogramsPerSquareMeter[kCellNearCap]) /
                    std::max(st.chemicalCrustMassKilogramsPerSquareMeter[kCellNearCap], 1.0);
                cell3HeightStep1 = st.chemicalCrustThicknessMeters[kCellHitCap];
                cell3MassDriftStep1 =
                    std::abs(st.chemicalCrustMassKilogramsPerSquareMeter[kCellHitCap] + st.mantleSourceMassDeltaKilogramsPerSquareMeter[kCellHitCap]) /
                    std::max(st.chemicalCrustMassKilogramsPerSquareMeter[kCellHitCap], 1.0);
            }
        }
        capEngine.shutdown();

        const auto& gpuState = capWorld.currentPlanetState;
        const double c0MassDrift =
            std::abs(gpuState.chemicalCrustMassKilogramsPerSquareMeter[kCellNearCap] + gpuState.mantleSourceMassDeltaKilogramsPerSquareMeter[kCellNearCap]) /
            std::max(gpuState.chemicalCrustMassKilogramsPerSquareMeter[kCellNearCap], 1.0);
        const double c0FelsicDrift =
            std::abs(gpuState.chemicalCrustMassKilogramsPerSquareMeter[kCellNearCap] * gpuState.crustFelsicFraction[kCellNearCap] +
                     gpuState.mantleFelsicMassDeltaKilogramsPerSquareMeter[kCellNearCap]) /
            std::max(gpuState.chemicalCrustMassKilogramsPerSquareMeter[kCellNearCap] * 0.85, 1.0);
        const double c3MassDrift =
            std::abs(gpuState.chemicalCrustMassKilogramsPerSquareMeter[kCellHitCap] + gpuState.mantleSourceMassDeltaKilogramsPerSquareMeter[kCellHitCap]) /
            std::max(gpuState.chemicalCrustMassKilogramsPerSquareMeter[kCellHitCap], 1.0);
        const double c3FelsicDrift =
            std::abs(gpuState.chemicalCrustMassKilogramsPerSquareMeter[kCellHitCap] * gpuState.crustFelsicFraction[kCellHitCap] +
                     gpuState.mantleFelsicMassDeltaKilogramsPerSquareMeter[kCellHitCap]) /
            std::max(gpuState.chemicalCrustMassKilogramsPerSquareMeter[kCellHitCap] * 0.85, 1.0);
        const double c1MassDrift =
            std::abs(gpuState.chemicalCrustMassKilogramsPerSquareMeter[kCellOverCap] + gpuState.mantleSourceMassDeltaKilogramsPerSquareMeter[kCellOverCap]) /
            std::max(gpuState.chemicalCrustMassKilogramsPerSquareMeter[kCellOverCap], 1.0);
        const double c1ThicknessDiff = std::abs(gpuState.chemicalCrustThicknessMeters[kCellOverCap] - 37361.49);

        // Re-extraction phase on kCellRemelt's exact post-remelt enriched mantle: solidify surface (400 K) over hot plume (2050 K)
        // and verify re-extraction grows crust while conserving total and felsic mass on GPU.
        engine::world::SimulationWorldState reextractWorld = engine::world::createInitialSimulationWorld(95ULL);
        reextractWorld.planetConfiguration = capWorld.planetConfiguration;
        reextractWorld.initialPlanetState = remeltSnapshot;
        {
            const double hFluid = reextractWorld.initialPlanetState.fluidDepthMeters[kCellRemelt];
            const double coldTheta = material::computeSpecificEnthalpyEquivalentKelvin(400.0, primaryMat);
            const auto coldEq = material::equilibratePhaseFromEnthalpy(coldTheta, primaryMat);
            reextractWorld.initialPlanetState.depthTemperatureProduct[kCellRemelt] = hFluid * coldTheta;
            reextractWorld.initialPlanetState.temperatureKelvin[kCellRemelt] = coldEq.temperatureKelvin;
            reextractWorld.initialPlanetState.solidFraction[kCellRemelt] = coldEq.solidFraction;
            reextractWorld.initialPlanetState.crustThicknessMeters[kCellRemelt] = 50.0;
            reextractWorld.initialPlanetState.mantleTemperatureDeltaKelvin[kCellRemelt] = upperDeltaHotPlume;
        }
        reextractWorld.currentPlanetState = reextractWorld.initialPlanetState;
        const double preReextractCrustMass2 = reextractWorld.initialPlanetState.chemicalCrustMassKilogramsPerSquareMeter[kCellRemelt];

        render::simulation::GpuSimulationEngine reextractEngine;
        if (!reextractEngine.initialize(graphicsDevice, reextractWorld)) {
            return false;
        }
        {
            SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            reextractEngine.dispatchRadiativeTimeJump(cmd, reextractWorld, 30.0 * 86400.0);
            SDL_SubmitGPUCommandBuffer(cmd);
            SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
        }
        const bool syncedReextract = reextractEngine.syncCurrentPlanetStateBlocking(reextractWorld);
        reextractEngine.shutdown();
        if (!syncedReextract) {
            return false;
        }
        const auto& reState = reextractWorld.currentPlanetState;
        const double c2ReextractMassDrift =
            std::abs(reState.chemicalCrustMassKilogramsPerSquareMeter[kCellRemelt] + reState.mantleSourceMassDeltaKilogramsPerSquareMeter[kCellRemelt]) /
            std::max(reState.chemicalCrustMassKilogramsPerSquareMeter[kCellRemelt], 1.0);
        const double c2ReextractFelsicDrift =
            std::abs(reState.chemicalCrustMassKilogramsPerSquareMeter[kCellRemelt] * reState.crustFelsicFraction[kCellRemelt] +
                     reState.mantleFelsicMassDeltaKilogramsPerSquareMeter[kCellRemelt]) /
            std::max(initialFelsicCell2, 1.0);
        const bool c2ReextractedCrust =
            reState.chemicalCrustMassKilogramsPerSquareMeter[kCellRemelt] > preReextractCrustMass2 + 100.0;

        const bool capContractOk =
            (cell0HeightStep1 > 34901.0 && cell0HeightStep1 <= 35000.01) &&
            (gpuState.chemicalCrustThicknessMeters[kCellNearCap] >= cell0HeightStep1 - 0.01 &&
             gpuState.chemicalCrustThicknessMeters[kCellNearCap] <= 35000.01) &&
            (cell0MassDriftStep1 < 1.0e-5) &&
            (c0MassDrift < 1.0e-5) &&
            (c0FelsicDrift < 1.0e-5) &&
            (cell3HeightStep1 >= 34999.5 && cell3HeightStep1 <= 35000.01) &&
            (gpuState.chemicalCrustThicknessMeters[kCellHitCap] >= 34999.5 &&
             gpuState.chemicalCrustThicknessMeters[kCellHitCap] <= 35000.01) &&
            (cell3MassDriftStep1 < 1.0e-5) &&
            (c3MassDrift < 1.0e-5) &&
            (c3FelsicDrift < 1.0e-5) &&
            (c1ThicknessDiff < 0.25) &&
            (c1MassDrift < 1.0e-5) &&
            (c2RemeltMassDrift < 1.0e-5) &&
            (c2RemeltFelsicDrift < 1.0e-5) &&
            (c2FelsicReturned > 1.0) &&
            c2ReextractedCrust &&
            (c2ReextractMassDrift < 1.0e-5) &&
            (c2ReextractFelsicDrift < 1.0e-5);
        std::printf(
            "[test-gpu] #95/#112 GPU cap & remelt/re-extract: c0(%.2f->%.2f err=%.1e/%.1e) c3_cap(%.2f->%.2f err=%.1e/%.1e) | c1_overcap(h=%.2f err=%.1e) | c2_remelt(ret=%.1f err=%.1e) -> reextract(dM=%.1f err=%.1e/%.1e)\n",
            cell0HeightStep1, gpuState.chemicalCrustThicknessMeters[kCellNearCap], c0MassDrift, c0FelsicDrift,
            cell3HeightStep1, gpuState.chemicalCrustThicknessMeters[kCellHitCap], c3MassDrift, c3FelsicDrift,
            gpuState.chemicalCrustThicknessMeters[kCellOverCap], c1MassDrift,
            c2FelsicReturned, c2RemeltFelsicDrift,
            reState.chemicalCrustMassKilogramsPerSquareMeter[kCellRemelt] - preReextractCrustMass2,
            c2ReextractMassDrift, c2ReextractFelsicDrift
        );
        if (!capContractOk) {
            std::fprintf(stderr, "[test-gpu] FAILED (#95/#112 GPU near-cap, over-cap & remelt/re-extract contract)\n");
            return false;
        }
    }

    // 11. Regression (#95 review P1): Independent analytical Shaw (1970) equilibrium batch melting
    //     C_liquid = C_source / (F + D * (1 - F)) driven by the two-branch Katz, Spiegelman & Langmuir (2003,
    //     §2.1 Eq. 2-10 & Table 2) dry peridotite isobaric melt fraction F(3.5 GPa, T_u) evaluated directly at
    //     equilibrium upper-mantle temperature T_u (zero ad-hoc latent-heat shift in the liquidus span).
    //     Verifies independently computed Table 2 expectations across every regime:
    //       - below solidus (1700.0 K) and at solidus (1761.525 K): F = 0, zero chemical melt extracted while lid grows;
    //       - incipient lherzolite (+3.475 K above solidus, 1765.0 K) and mid-lherzolite (1800.0 K);
    //       - clinopyroxene exhaustion knee (T_cpx_out ~= 1837.295934 K, F_cpx_out = 5/26, C_L = 39/110);
    //       - mid-harzburgite branch (2000.0 K) + 1.5x enriched source linear scaling (C_source = 0.15);
    //       - exact liquidus (2186.15 K) and super-liquidus plume (2580.0 K): F = 1, C_liquid == C_source == 0.10;
    //       - timestep semigroup consistency (1x10d vs 10x1d and 1x1mo vs 30x1d + remainder) + mass/felsic closure.
    {
        constexpr double secondsPerDay = 86400.0;
        constexpr double canonicalMonthSeconds = (365.25 / 12.0) * secondsPerDay; // 30.4375 days
        constexpr double celsiusToKelvinOffset = 273.15;
        constexpr double referencePressureGigapascals = 3.5;

        // Raw published Katz, Spiegelman & Langmuir (2003, G3, Table 2) dry peridotite coefficients:
        constexpr double solidusCoefficientZero = 1085.7;
        constexpr double solidusCoefficientOne = 132.9;
        constexpr double solidusCoefficientTwo = -5.1;
        constexpr double lherzoliteLiquidusCoefficientZero = 1475.0;
        constexpr double lherzoliteLiquidusCoefficientOne = 80.0;
        constexpr double lherzoliteLiquidusCoefficientTwo = -3.2;
        constexpr double liquidusCoefficientZero = 1780.0;
        constexpr double liquidusCoefficientOne = 45.0;
        constexpr double liquidusCoefficientTwo = -2.0;
        constexpr double clinopyroxeneModalFraction = 0.15;
        constexpr double clinopyroxeneReactionConstantZero = 0.5;
        constexpr double clinopyroxeneReactionConstantOne = 0.08;
        constexpr double lherzoliteMeltingExponent = 1.5;
        constexpr double harzburgiteMeltingExponent = 1.5;
        constexpr double bulkPartitionCoefficient = 1.0 / 9.0; // Shaw (1970) Eq. (11)

        const double pressureSquared = referencePressureGigapascals * referencePressureGigapascals;
        const double independentSolidusKelvin =
            solidusCoefficientZero + solidusCoefficientOne * referencePressureGigapascals +
            solidusCoefficientTwo * pressureSquared + celsiusToKelvinOffset;
        const double independentLherzoliteLiquidusKelvin =
            lherzoliteLiquidusCoefficientZero + lherzoliteLiquidusCoefficientOne * referencePressureGigapascals +
            lherzoliteLiquidusCoefficientTwo * pressureSquared + celsiusToKelvinOffset;
        const double independentLiquidusKelvin =
            liquidusCoefficientZero + liquidusCoefficientOne * referencePressureGigapascals +
            liquidusCoefficientTwo * pressureSquared + celsiusToKelvinOffset;
        const double clinopyroxeneReactionCoefficient =
            clinopyroxeneReactionConstantZero + clinopyroxeneReactionConstantOne * referencePressureGigapascals;
        const double independentClinopyroxeneExhaustionFraction =
            clinopyroxeneModalFraction / clinopyroxeneReactionCoefficient;
        const double independentClinopyroxeneExhaustionKelvin =
            independentSolidusKelvin +
            std::pow(independentClinopyroxeneExhaustionFraction, 1.0 / lherzoliteMeltingExponent) *
                (independentLherzoliteLiquidusKelvin - independentSolidusKelvin);

        auto evaluateIndependentKatzMeltFraction = [&](double equilibriumTemperatureKelvin) -> double {
            if (equilibriumTemperatureKelvin <= independentSolidusKelvin) {
                return 0.0;
            }
            if (equilibriumTemperatureKelvin >= independentLiquidusKelvin) {
                return 1.0;
            }
            if (equilibriumTemperatureKelvin <= independentClinopyroxeneExhaustionKelvin) {
                const double normalizedLherzolite =
                    (equilibriumTemperatureKelvin - independentSolidusKelvin) /
                    (independentLherzoliteLiquidusKelvin - independentSolidusKelvin);
                return std::pow(normalizedLherzolite, lherzoliteMeltingExponent);
            }
            const double normalizedHarzburgite =
                (equilibriumTemperatureKelvin - independentClinopyroxeneExhaustionKelvin) /
                (independentLiquidusKelvin - independentClinopyroxeneExhaustionKelvin);
            return independentClinopyroxeneExhaustionFraction +
                   (1.0 - independentClinopyroxeneExhaustionFraction) *
                       std::pow(normalizedHarzburgite, harzburgiteMeltingExponent);
        };
        auto evaluateIndependentShawLiquidFelsic = [&](double sourceFelsicFraction, double equilibriumTemperatureKelvin) -> double {
            const double meltFraction = evaluateIndependentKatzMeltFraction(equilibriumTemperatureKelvin);
            return std::clamp(
                sourceFelsicFraction / (meltFraction + bulkPartitionCoefficient * (1.0 - meltFraction)),
                0.0,
                1.0
            );
        };

        struct BatchMeltingProbeCase {
            std::uint32_t cellIndex;
            double targetTemperatureKelvin;
            double sourceFelsicFraction;
            double initialConductiveLidMeters;
            bool expectZeroMeltExtraction;
        };

        constexpr std::size_t probeCaseCount = 9U;
        const BatchMeltingProbeCase probeCases[probeCaseCount] = {
            {100U, 1700.0, 0.10, 5.0, true},                                        // 0: subsolidus (F = 0)
            {2000U, independentSolidusKelvin, 0.10, 5.0, true},                     // 1: exact solidus 1761.525 K (F = 0)
            {4000U, 1765.0, 0.10, 5.0, false},                                      // 2: incipient lherzolite (F ~= 0.00189)
            {6000U, 1800.0, 0.10, 5.0, false},                                      // 3: mid-lherzolite branch (F ~= 0.06958)
            {8000U, independentClinopyroxeneExhaustionKelvin, 0.10, 5.0, false},    // 4: cpx-out knee (F = 5/26 ~= 0.19231)
            {10000U, 2000.0, 0.10, 70000.0, false},                                 // 5: mid-harzburgite branch (F ~= 0.44957)
            {12000U, independentLiquidusKelvin, 0.10, 70000.0, false},              // 6: exact liquidus 2186.15 K (F = 1, C_L = 0.10)
            {14000U, 2580.0, 0.10, 70000.0, false},                                 // 7: super-liquidus plume 2580 K (F = 1, C_L = 0.10)
            {16000U, 2000.0, 0.15, 70000.0, false},                                 // 8: enriched harzburgite (1.5x C_source check)
        };

        auto buildBatchMeltingWorld = [&]() {
            engine::world::SimulationWorldState world = engine::world::createInitialSimulationWorld(95ULL);
            world.planetConfiguration.enableRadiativeCoolingToSpace = false;
            world.planetConfiguration.astronomyConfiguration.enableSolarInsolation = false;
            world.planetConfiguration.interiorConfiguration.enableRadiogenicDecay = false;
            world.planetConfiguration.interiorConfiguration.enableInteriorGeothermalHeat = true;
            world.planetConfiguration.interiorConfiguration.enableDifferentiationAndIsostasy = true;
            world.planetConfiguration.interiorConfiguration.upperMantleLateralDiffusivitySquareMetersPerSecond = 0.0;
            world.planetConfiguration.interiorConfiguration.lowerMantleLateralDiffusivitySquareMetersPerSecond = 0.0;
            world.planetConfiguration.interiorConfiguration.broadInhibitionDiffusivitySquareMetersPerSecond = 0.0;
            world.planetConfiguration.interiorConfiguration.rayleighBenardPlumeConductanceWattsPerSquareMeterKelvin = 0.0;
            world.initialPlanetState = planet::initializePlanetState(world.planetGrid, world.planetConfiguration);

            const auto& interiorConfiguration = world.planetConfiguration.interiorConfiguration;
            const auto primaryMaterial = world.initialPlanetState.primaryFluidMaterial;
            const double initialSourceMass =
                interior::computeInitialUpperMantleSourceMassKilogramsPerSquareMeter(interiorConfiguration);
            const double initialFelsicMass =
                interior::computeInitialUpperMantleFelsicMassKilogramsPerSquareMeter(interiorConfiguration);
            const double coldSpecificEnthalpy =
                material::computeSpecificEnthalpyEquivalentKelvin(400.0, primaryMaterial);
            const auto coldPhaseEquilibrium =
                material::equilibratePhaseFromEnthalpy(coldSpecificEnthalpy, primaryMaterial);

            for (std::size_t caseIndex = 0U; caseIndex < probeCaseCount; ++caseIndex) {
                const BatchMeltingProbeCase& probeCase = probeCases[caseIndex];
                const std::uint32_t cellIndex = probeCase.cellIndex;
                const double fluidDepth = world.initialPlanetState.fluidDepthMeters[cellIndex];
                world.initialPlanetState.depthTemperatureProduct[cellIndex] = fluidDepth * coldSpecificEnthalpy;
                world.initialPlanetState.temperatureKelvin[cellIndex] = coldPhaseEquilibrium.temperatureKelvin;
                world.initialPlanetState.solidFraction[cellIndex] = coldPhaseEquilibrium.solidFraction;
                world.initialPlanetState.crustThicknessMeters[cellIndex] = probeCase.initialConductiveLidMeters;
                world.initialPlanetState.mantleTemperatureDeltaKelvin[cellIndex] =
                    probeCase.targetTemperatureKelvin - interiorConfiguration.initialMantlePotentialTemperatureKelvin;
                world.initialPlanetState.chemicalCrustThicknessMeters[cellIndex] = 0.0;
                world.initialPlanetState.chemicalCrustMassKilogramsPerSquareMeter[cellIndex] = 0.0;
                world.initialPlanetState.mantleSourceMassDeltaKilogramsPerSquareMeter[cellIndex] = 0.0;
                world.initialPlanetState.mantleFelsicMassDeltaKilogramsPerSquareMeter[cellIndex] =
                    probeCase.sourceFelsicFraction * initialSourceMass - initialFelsicMass;
                world.initialPlanetState.crustFelsicFraction[cellIndex] = 0.0;
                world.initialPlanetState.crustBulkDensityKilogramsPerCubicMeter[cellIndex] =
                    interior::computeCrustBulkDensityKilogramsPerCubicMeter(interiorConfiguration, 0.0);
            }
            world.currentPlanetState = world.initialPlanetState;
            world.isSimulationPaused = true;
            engine::world::switchActiveViewMode(world, engine::camera::ViewMode::OrbitalGlobe);
            return world;
        };

        // 11a. 1-day GPU jump verifying independent Katz (2003) + Shaw (1970) expectations across all 9 probe cases.
        engine::world::SimulationWorldState singleDayWorld = buildBatchMeltingWorld();
        render::simulation::GpuSimulationEngine singleDayEngine;
        if (!singleDayEngine.initialize(graphicsDevice, singleDayWorld)) {
            return false;
        }
        {
            SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            singleDayEngine.dispatchRadiativeTimeJump(commandBuffer, singleDayWorld, secondsPerDay);
            SDL_SubmitGPUCommandBuffer(commandBuffer);
            SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
        }
        const bool singleDaySynced = singleDayEngine.syncCurrentPlanetStateBlocking(singleDayWorld);
        singleDayEngine.shutdown();
        if (!singleDaySynced) {
            return false;
        }

        const auto& dayConfiguration = singleDayWorld.planetConfiguration.interiorConfiguration;
        const auto& dayPlanetState = singleDayWorld.currentPlanetState;
        const double initialSourceMass =
            interior::computeInitialUpperMantleSourceMassKilogramsPerSquareMeter(dayConfiguration);
        const double initialFelsicMass =
            interior::computeInitialUpperMantleFelsicMassKilogramsPerSquareMeter(dayConfiguration);

        double maximumAnalyticError = 0.0;
        double maximumTotalMassDrift = 0.0;
        double maximumFelsicMassDrift = 0.0;
        double measuredLiquidFelsic[probeCaseCount]{};
        double measuredCrustMass[probeCaseCount]{};
        bool subsolidusGuardsPassed = true;
        bool supersolidusExtractionPassed = true;

        for (std::size_t caseIndex = 0U; caseIndex < probeCaseCount; ++caseIndex) {
            const BatchMeltingProbeCase& probeCase = probeCases[caseIndex];
            const std::uint32_t cellIndex = probeCase.cellIndex;
            const double upperMantleTemperature =
                dayConfiguration.initialMantlePotentialTemperatureKelvin +
                dayPlanetState.mantleTemperatureDeltaKelvin[cellIndex];
            const double crustMass = dayPlanetState.chemicalCrustMassKilogramsPerSquareMeter[cellIndex];
            const double liquidFelsicFraction = dayPlanetState.crustFelsicFraction[cellIndex];
            measuredCrustMass[caseIndex] = crustMass;
            measuredLiquidFelsic[caseIndex] = liquidFelsicFraction;

            if (probeCase.expectZeroMeltExtraction) {
                const bool lidGrewIndependently =
                    dayPlanetState.crustThicknessMeters[cellIndex] > probeCase.initialConductiveLidMeters + 1.0e-4;
                const bool zeroChemicalExtraction =
                    (crustMass == 0.0) &&
                    (dayPlanetState.chemicalCrustThicknessMeters[cellIndex] == 0.0) &&
                    (dayPlanetState.mantleSourceMassDeltaKilogramsPerSquareMeter[cellIndex] == 0.0);
                subsolidusGuardsPassed = subsolidusGuardsPassed && lidGrewIndependently && zeroChemicalExtraction;
            } else {
                supersolidusExtractionPassed = supersolidusExtractionPassed && (crustMass > 0.1);
                const double expectedLiquidFelsic =
                    evaluateIndependentShawLiquidFelsic(probeCase.sourceFelsicFraction, upperMantleTemperature);
                maximumAnalyticError =
                    std::max(maximumAnalyticError, std::abs(liquidFelsicFraction - expectedLiquidFelsic));
            }

            const double initialFelsicDelta = probeCase.sourceFelsicFraction * initialSourceMass - initialFelsicMass;
            const double totalMassDrift =
                std::abs(crustMass + dayPlanetState.mantleSourceMassDeltaKilogramsPerSquareMeter[cellIndex]) /
                std::max(crustMass, 1.0);
            const double felsicScale = std::max(crustMass * liquidFelsicFraction, std::abs(initialFelsicDelta));
            const double felsicMassDrift =
                std::abs(crustMass * liquidFelsicFraction +
                         (dayPlanetState.mantleFelsicMassDeltaKilogramsPerSquareMeter[cellIndex] - initialFelsicDelta)) /
                std::max(felsicScale, 1.0);
            maximumTotalMassDrift = std::max(maximumTotalMassDrift, totalMassDrift);
            maximumFelsicMassDrift = std::max(maximumFelsicMassDrift, felsicMassDrift);
        }

        const double enrichedSourceRatio = measuredLiquidFelsic[8] / std::max(measuredLiquidFelsic[5], 1.0e-9);
        const bool tableBoundariesExact =
            (std::abs(independentSolidusKelvin - 1761.525) < 1.0e-12) &&
            (std::abs(independentLherzoliteLiquidusKelvin - 1988.95) < 1.0e-12) &&
            (std::abs(independentLiquidusKelvin - 2186.15) < 1.0e-12);
        const bool monotonicSupersolidusCurve =
            (measuredLiquidFelsic[2] > measuredLiquidFelsic[3]) &&
            (measuredLiquidFelsic[3] > measuredLiquidFelsic[4]) &&
            (measuredLiquidFelsic[4] > measuredLiquidFelsic[5]) &&
            (measuredLiquidFelsic[5] > measuredLiquidFelsic[6]);

        // 11b. Timestep semigroup consistency:
        //      (i) 1x10d vs 10x1d AND
        //      (ii) 1x1mo (single 30.4375-day GPU dispatch) vs 30x1d + 10.5h (31 sub-dispatches).
        auto runBatchMeltingSchedule = [&](const std::vector<double>& stepDurationsSeconds,
                                           engine::world::SimulationWorldState& outputWorld) -> bool {
            outputWorld = buildBatchMeltingWorld();
            render::simulation::GpuSimulationEngine scheduleEngine;
            if (!scheduleEngine.initialize(graphicsDevice, outputWorld)) {
                return false;
            }
            {
                SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
                for (double stepDurationSeconds : stepDurationsSeconds) {
                    scheduleEngine.dispatchRadiativeTimeJump(commandBuffer, outputWorld, stepDurationSeconds);
                }
                SDL_SubmitGPUCommandBuffer(commandBuffer);
                SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
            }
            const bool synced = scheduleEngine.syncCurrentPlanetStateBlocking(outputWorld);
            scheduleEngine.shutdown();
            return synced;
        };

        engine::world::SimulationWorldState worldSingleTenDays, worldTenSingleDays, worldSingleMonth, worldSplitMonth;
        std::vector<double> tenDailySteps(10U, secondsPerDay);
        std::vector<double> splitMonthSteps(30U, secondsPerDay);
        splitMonthSteps.push_back(canonicalMonthSeconds - 30.0 * secondsPerDay);
        if (!runBatchMeltingSchedule({10.0 * secondsPerDay}, worldSingleTenDays) ||
            !runBatchMeltingSchedule(tenDailySteps, worldTenSingleDays) ||
            !runBatchMeltingSchedule({canonicalMonthSeconds}, worldSingleMonth) ||
            !runBatchMeltingSchedule(splitMonthSteps, worldSplitMonth)) {
            return false;
        }

        double maximumTenDayFelsicDifference = 0.0;
        double maximumOneMonthFelsicDifference = 0.0;
        double maximumOneMonthMassRelativeDifference = 0.0;
        bool multiStepSubsolidusZero = true;
        for (std::size_t caseIndex = 0U; caseIndex < probeCaseCount; ++caseIndex) {
            const BatchMeltingProbeCase& probeCase = probeCases[caseIndex];
            const std::uint32_t cellIndex = probeCase.cellIndex;
            maximumTenDayFelsicDifference = std::max(
                maximumTenDayFelsicDifference,
                std::abs(worldSingleTenDays.currentPlanetState.crustFelsicFraction[cellIndex] -
                         worldTenSingleDays.currentPlanetState.crustFelsicFraction[cellIndex])
            );
            maximumOneMonthFelsicDifference = std::max(
                maximumOneMonthFelsicDifference,
                std::abs(worldSingleMonth.currentPlanetState.crustFelsicFraction[cellIndex] -
                         worldSplitMonth.currentPlanetState.crustFelsicFraction[cellIndex])
            );
            const double singleMonthMass =
                worldSingleMonth.currentPlanetState.chemicalCrustMassKilogramsPerSquareMeter[cellIndex];
            const double splitMonthMass =
                worldSplitMonth.currentPlanetState.chemicalCrustMassKilogramsPerSquareMeter[cellIndex];
            if (probeCase.expectZeroMeltExtraction) {
                multiStepSubsolidusZero =
                    multiStepSubsolidusZero && (singleMonthMass == 0.0) && (splitMonthMass == 0.0);
            } else {
                maximumOneMonthMassRelativeDifference = std::max(
                    maximumOneMonthMassRelativeDifference,
                    std::abs(singleMonthMass - splitMonthMass) / std::max(singleMonthMass, 1.0)
                );
            }
        }

        const bool batchMeltingContractPassed =
            tableBoundariesExact &&
            subsolidusGuardsPassed &&
            multiStepSubsolidusZero &&
            supersolidusExtractionPassed &&
            monotonicSupersolidusCurve &&
            (maximumAnalyticError < 1.0e-5) &&
            (std::abs(measuredLiquidFelsic[2] - 0.88660341) < 1.0e-4) &&
            (std::abs(measuredLiquidFelsic[3] - 0.57815588) < 1.0e-4) &&
            (std::abs(measuredLiquidFelsic[4] - (39.0 / 110.0)) < 1.0e-4) &&
            (std::abs(measuredLiquidFelsic[5] - 0.19579825) < 1.0e-4) &&
            (std::abs(measuredLiquidFelsic[6] - 0.10) < 1.0e-6) &&
            (std::abs(measuredLiquidFelsic[7] - 0.10) < 1.0e-6) &&
            (std::abs(enrichedSourceRatio - 1.5) < 1.0e-4) &&
            (maximumTotalMassDrift < 1.0e-6) &&
            (maximumFelsicMassDrift < 1.0e-6) &&
            (maximumTenDayFelsicDifference < 1.0e-6) &&
            (maximumOneMonthFelsicDifference < 1.0e-5) &&
            (maximumOneMonthMassRelativeDifference < 1.0e-4);

        std::printf(
            "[test-gpu] #95 review P1 Katz(2003)+Shaw(1970) GPU: subsol(1700K=%.1fkg, 1761.525K=%.1fkg) | "
            "lherz(1765K=%.5f, 1800K=%.5f) | cpxOut(1837.30K=%.5f) | harz(2000K=%.5f, enriched=%.5f ratio=%.5f) | "
            "liq(2186.15K=%.5f, 2580K=%.5f) | analyticErr=%.2e | massDrift=%.2e/%.2e | stepDiff(10d=%.2e 1mo=%.2e mass=%.2e)\n",
            measuredCrustMass[0], measuredCrustMass[1],
            measuredLiquidFelsic[2], measuredLiquidFelsic[3],
            measuredLiquidFelsic[4],
            measuredLiquidFelsic[5], measuredLiquidFelsic[8], enrichedSourceRatio,
            measuredLiquidFelsic[6], measuredLiquidFelsic[7],
            maximumAnalyticError, maximumTotalMassDrift, maximumFelsicMassDrift,
            maximumTenDayFelsicDifference, maximumOneMonthFelsicDifference, maximumOneMonthMassRelativeDifference
        );
        if (!batchMeltingContractPassed) {
            std::fprintf(stderr, "[test-gpu] FAILED (#95 review P1 Katz 2003 + Shaw 1970 batch melting contract)\n");
            return false;
        }
    }

    // 12. Regression (#95 review P2): Near-solidus equilibrium melt-supply limit (Katz et al. 2003 §2.1).
    //     Verifies from exact solidus (1761.525 K, F = 0) through several small positive F values (including the
    //     exact reviewer case 1761.525250 K / 6h step where F * M_source ~= 1.05 kg/m^2 < lid demand 4.13 kg/m^2)
    //     that GPU crustal extraction never draws solid residue across single or subdivided steps (1x6h, 6x1h, 2x6h),
    //     while new melting (temperature rise) and Rayleigh-Benard lower-mantle upwelling physically replenish supply.
    {
        constexpr double secondsPerHour = 3600.0;
        constexpr double sixHoursSeconds = 6.0 * secondsPerHour;
        constexpr double dryPeridotiteSolidusKelvin = 1761.525;
        constexpr double dryPeridotiteLherzoliteSpanKelvin = 227.425;
        constexpr double lherzoliteMeltingExponent = 1.5;
        constexpr double bulkPartitionCoefficient = 1.0 / 9.0; // Shaw (1970) Eq. (11)
        constexpr double primitiveSourceFelsicFraction = 0.10;

        auto evaluateIndependentNearSolidusKatzFraction = [&](double temperatureKelvin) -> double {
            if (temperatureKelvin <= dryPeridotiteSolidusKelvin) {
                return 0.0;
            }
            const double normalizedExcess =
                (temperatureKelvin - dryPeridotiteSolidusKelvin) / dryPeridotiteLherzoliteSpanKelvin;
            return std::pow(normalizedExcess, lherzoliteMeltingExponent);
        };
        auto evaluateIndependentNearSolidusShawFelsic = [&](double temperatureKelvin) -> double {
            const double meltFraction = evaluateIndependentNearSolidusKatzFraction(temperatureKelvin);
            return std::clamp(
                primitiveSourceFelsicFraction / (meltFraction + bulkPartitionCoefficient * (1.0 - meltFraction)),
                0.0,
                1.0
            );
        };

        struct NearSolidusLimitCase {
            std::uint32_t cellIndex;
            double initialTemperatureKelvin;
            bool expectZeroExtraction;
            bool expectMeltSupplyLimited;
        };
        constexpr std::size_t nearSolidusCaseCount = 7U;
        const NearSolidusLimitCase nearSolidusCases[nearSolidusCaseCount] = {
            {2000U, 1761.525000, true, false},   // exact solidus (F = 0, maxMelt = 0 kg/m^2)
            {3000U, 1761.525050, false, true},   // +0.05 mK above solidus (F ~= 1.03e-10, maxMelt ~= 0.094 kg/m^2)
            {4000U, 1761.525250, false, true},   // +0.25 mK reviewer case (F ~= 1.15e-9, maxMelt ~= 1.050 kg/m^2)
            {5000U, 1761.525500, false, true},   // +0.50 mK above solidus (F ~= 3.26e-9, maxMelt ~= 2.970 kg/m^2)
            {6000U, 1761.550000, false, false},  // +25 mK above solidus (F ~= 1.15e-6, maxMelt ~= 1050 kg/m^2)
            {7000U, 1762.000000, false, false},  // +0.475 K above solidus (F ~= 9.55e-5, maxMelt ~= 8.70e4 kg/m^2)
            {8000U, 1770.000000, false, false},  // +8.475 K above solidus (F ~= 7.19e-3, maxMelt ~= 6.55e6 kg/m^2)
        };

        auto buildNearSolidusWorld = [&](bool enableRayleighBenardUpwelling) {
            engine::world::SimulationWorldState world = engine::world::createInitialSimulationWorld(95ULL);
            world.planetConfiguration.enableRadiativeCoolingToSpace = false;
            world.planetConfiguration.astronomyConfiguration.enableSolarInsolation = false;
            world.planetConfiguration.interiorConfiguration.enableRadiogenicDecay = false;
            world.planetConfiguration.interiorConfiguration.enableInteriorGeothermalHeat = true;
            world.planetConfiguration.interiorConfiguration.enableDifferentiationAndIsostasy = true;
            world.planetConfiguration.interiorConfiguration.upperMantleLateralDiffusivitySquareMetersPerSecond = 0.0;
            world.planetConfiguration.interiorConfiguration.lowerMantleLateralDiffusivitySquareMetersPerSecond = 0.0;
            world.planetConfiguration.interiorConfiguration.broadInhibitionDiffusivitySquareMetersPerSecond = 0.0;
            if (!enableRayleighBenardUpwelling) {
                world.planetConfiguration.interiorConfiguration.rayleighBenardPlumeConductanceWattsPerSquareMeterKelvin = 0.0;
            } else {
                // Keep Ra_loc supercritical at the cold 1761.525 K solidus (where Frank-Kamenetskii viscosity
                // is 5.36x higher than at the 1850 K reference) so lower-mantle upwelling activates cleanly.
                world.planetConfiguration.interiorConfiguration.mantleReferenceViscosityPascalSeconds *= 0.1;
            }
            world.initialPlanetState = planet::initializePlanetState(world.planetGrid, world.planetConfiguration);

            const auto& interiorConfiguration = world.planetConfiguration.interiorConfiguration;
            const auto primaryMaterial = world.initialPlanetState.primaryFluidMaterial;
            const double coldSpecificEnthalpy =
                material::computeSpecificEnthalpyEquivalentKelvin(400.0, primaryMaterial);
            const auto coldPhaseEquilibrium =
                material::equilibratePhaseFromEnthalpy(coldSpecificEnthalpy, primaryMaterial);

            for (std::size_t caseIndex = 0U; caseIndex < nearSolidusCaseCount; ++caseIndex) {
                const NearSolidusLimitCase& limitCase = nearSolidusCases[caseIndex];
                const std::uint32_t cellIndex = limitCase.cellIndex;
                const double fluidDepth = world.initialPlanetState.fluidDepthMeters[cellIndex];
                world.initialPlanetState.depthTemperatureProduct[cellIndex] = fluidDepth * coldSpecificEnthalpy;
                world.initialPlanetState.temperatureKelvin[cellIndex] = coldPhaseEquilibrium.temperatureKelvin;
                world.initialPlanetState.solidFraction[cellIndex] = coldPhaseEquilibrium.solidFraction;
                world.initialPlanetState.crustThicknessMeters[cellIndex] = 5.0;
                world.initialPlanetState.mantleTemperatureDeltaKelvin[cellIndex] =
                    limitCase.initialTemperatureKelvin - interiorConfiguration.initialMantlePotentialTemperatureKelvin;
                world.initialPlanetState.chemicalCrustThicknessMeters[cellIndex] = 0.0;
                world.initialPlanetState.chemicalCrustMassKilogramsPerSquareMeter[cellIndex] = 0.0;
                world.initialPlanetState.mantleSourceMassDeltaKilogramsPerSquareMeter[cellIndex] = 0.0;
                world.initialPlanetState.mantleFelsicMassDeltaKilogramsPerSquareMeter[cellIndex] = 0.0;
                world.initialPlanetState.crustFelsicFraction[cellIndex] = 0.0;
                world.initialPlanetState.crustBulkDensityKilogramsPerCubicMeter[cellIndex] =
                    interior::computeCrustBulkDensityKilogramsPerCubicMeter(interiorConfiguration, 0.0);
            }
            world.currentPlanetState = world.initialPlanetState;
            world.isSimulationPaused = true;
            engine::world::switchActiveViewMode(world, engine::camera::ViewMode::OrbitalGlobe);
            return world;
        };

        auto runNearSolidusSchedule = [&](const std::vector<double>& stepDurationsSeconds,
                                          engine::world::SimulationWorldState& outputWorld) -> bool {
            render::simulation::GpuSimulationEngine scheduleEngine;
            if (!scheduleEngine.initialize(graphicsDevice, outputWorld)) {
                return false;
            }
            {
                SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
                for (double stepDurationSeconds : stepDurationsSeconds) {
                    scheduleEngine.dispatchRadiativeTimeJump(commandBuffer, outputWorld, stepDurationSeconds);
                }
                SDL_SubmitGPUCommandBuffer(commandBuffer);
                SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
            }
            const bool synced = scheduleEngine.syncCurrentPlanetStateBlocking(outputWorld);
            scheduleEngine.shutdown();
            return synced;
        };

        // 12a. Single 6h GPU jump across the full near-solidus sweep (solidus + 6 positive F regimes).
        engine::world::SimulationWorldState singleSixHourWorld = buildNearSolidusWorld(false);
        if (!runNearSolidusSchedule({sixHoursSeconds}, singleSixHourWorld)) {
            return false;
        }
        // 12b. Subdivided 6x1h GPU jump and extended 2x6h GPU jump on the same stagnant columns.
        engine::world::SimulationWorldState splitSixHourWorld = buildNearSolidusWorld(false);
        std::vector<double> sixOneHourSteps(6U, secondsPerHour);
        if (!runNearSolidusSchedule(sixOneHourSteps, splitSixHourWorld)) {
            return false;
        }
        engine::world::SimulationWorldState doubleSixHourWorld = buildNearSolidusWorld(false);
        if (!runNearSolidusSchedule({sixHoursSeconds, sixHoursSeconds}, doubleSixHourWorld)) {
            return false;
        }

        const auto& nearSolidusConfiguration = singleSixHourWorld.planetConfiguration.interiorConfiguration;
        const double initialSourceMass =
            interior::computeInitialUpperMantleSourceMassKilogramsPerSquareMeter(nearSolidusConfiguration);
        const auto& singleSixHourState = singleSixHourWorld.currentPlanetState;

        bool sweepPassed = true;
        double measuredExtractedMass[nearSolidusCaseCount]{};
        double expectedStartMaxMeltMass[nearSolidusCaseCount]{};
        double expectedEndMaxMeltMass[nearSolidusCaseCount]{};
        double maximumShawCompositionError = 0.0;
        double maximumMassConservationDrift = 0.0;
        double maximumFelsicConservationDrift = 0.0;

        for (std::size_t caseIndex = 0U; caseIndex < nearSolidusCaseCount; ++caseIndex) {
            const NearSolidusLimitCase& limitCase = nearSolidusCases[caseIndex];
            const std::uint32_t cellIndex = limitCase.cellIndex;
            const double endTemperatureKelvin =
                nearSolidusConfiguration.initialMantlePotentialTemperatureKelvin +
                singleSixHourState.mantleTemperatureDeltaKelvin[cellIndex];
            const double extractedMass =
                singleSixHourState.chemicalCrustMassKilogramsPerSquareMeter[cellIndex];
            const double liquidFelsicFraction = singleSixHourState.crustFelsicFraction[cellIndex];
            const double startMaxMeltMass =
                evaluateIndependentNearSolidusKatzFraction(limitCase.initialTemperatureKelvin) * initialSourceMass;
            const double endMaxMeltMass =
                evaluateIndependentNearSolidusKatzFraction(endTemperatureKelvin) * initialSourceMass;

            measuredExtractedMass[caseIndex] = extractedMass;
            expectedStartMaxMeltMass[caseIndex] = startMaxMeltMass;
            expectedEndMaxMeltMass[caseIndex] = endMaxMeltMass;

            const bool lidGrew = singleSixHourState.crustThicknessMeters[cellIndex] > 5.0 + 1.0e-4;
            if (limitCase.expectZeroExtraction) {
                sweepPassed = sweepPassed && lidGrew && (extractedMass == 0.0) &&
                              (singleSixHourState.mantleSourceMassDeltaKilogramsPerSquareMeter[cellIndex] == 0.0);
            } else {
                const bool withinEquilibriumMeltBound =
                    (extractedMass > 0.0) && (extractedMass <= startMaxMeltMass + 1.0e-5);
                bool regimeBoundMatched = withinEquilibriumMeltBound;
                if (limitCase.expectMeltSupplyLimited) {
                    const double relativeMeltCeilingError =
                        std::abs(extractedMass - endMaxMeltMass) / std::max(endMaxMeltMass, 1.0e-6);
                    regimeBoundMatched = regimeBoundMatched && (relativeMeltCeilingError < 2.0e-3);
                } else {
                    regimeBoundMatched = regimeBoundMatched && (extractedMass > 3.5) && (extractedMass < 5.0);
                }
                const double expectedShawFelsic = evaluateIndependentNearSolidusShawFelsic(endTemperatureKelvin);
                maximumShawCompositionError =
                    std::max(maximumShawCompositionError, std::abs(liquidFelsicFraction - expectedShawFelsic));
                sweepPassed = sweepPassed && lidGrew && regimeBoundMatched;
            }

            const double totalMassDrift =
                std::abs(extractedMass + singleSixHourState.mantleSourceMassDeltaKilogramsPerSquareMeter[cellIndex]) /
                std::max(extractedMass, 1.0);
            const double felsicMassDrift =
                std::abs(extractedMass * liquidFelsicFraction +
                         singleSixHourState.mantleFelsicMassDeltaKilogramsPerSquareMeter[cellIndex]) /
                std::max(extractedMass * liquidFelsicFraction, 1.0);
            maximumMassConservationDrift = std::max(maximumMassConservationDrift, totalMassDrift);
            maximumFelsicConservationDrift = std::max(maximumFelsicConservationDrift, felsicMassDrift);
        }

        // Verify reviewer cell 4000 (1761.525250 K) across 1x6h, 6x1h, and 2x6h without draining solid residue.
        constexpr std::uint32_t reviewerCellIndex = 4000U;
        const double reviewerStartMaxMelt = expectedStartMaxMeltMass[2];
        const double reviewerSingleSixHourMass = measuredExtractedMass[2];
        const double reviewerSplitSixHourMass =
            splitSixHourWorld.currentPlanetState.chemicalCrustMassKilogramsPerSquareMeter[reviewerCellIndex];
        const double reviewerDoubleSixHourMass =
            doubleSixHourWorld.currentPlanetState.chemicalCrustMassKilogramsPerSquareMeter[reviewerCellIndex];
        const bool stagnantMultiStepBounded =
            (reviewerSingleSixHourMass > 0.9 && reviewerSingleSixHourMass <= reviewerStartMaxMelt + 1.0e-5) &&
            (reviewerSplitSixHourMass > 0.9 && reviewerSplitSixHourMass <= reviewerStartMaxMelt + 1.0e-5) &&
            (reviewerDoubleSixHourMass > 0.9 && reviewerDoubleSixHourMass <= reviewerStartMaxMelt + 1.0e-5) &&
            (std::abs(reviewerSplitSixHourMass - reviewerSingleSixHourMass) < 1.0e-2) &&
            (std::abs(reviewerDoubleSixHourMass - reviewerSingleSixHourMass) < 1.0e-5);

        // 12c. Physical new-melting replenishment: warm the drained 1761.525250 K column to 1761.525500 K and run 6h.
        engine::world::SimulationWorldState warmedWorld = buildNearSolidusWorld(false);
        warmedWorld.initialPlanetState = singleSixHourWorld.currentPlanetState;
        warmedWorld.initialPlanetState.mantleTemperatureDeltaKelvin[reviewerCellIndex] =
            1761.525500 - nearSolidusConfiguration.initialMantlePotentialTemperatureKelvin;
        warmedWorld.currentPlanetState = warmedWorld.initialPlanetState;
        if (!runNearSolidusSchedule({sixHoursSeconds}, warmedWorld)) {
            return false;
        }
        const double warmedEndTemperatureKelvin =
            nearSolidusConfiguration.initialMantlePotentialTemperatureKelvin +
            warmedWorld.currentPlanetState.mantleTemperatureDeltaKelvin[reviewerCellIndex];
        const double warmedExpectedMaxMelt =
            evaluateIndependentNearSolidusKatzFraction(warmedEndTemperatureKelvin) * initialSourceMass;
        const double warmedExtractedMass =
            warmedWorld.currentPlanetState.chemicalCrustMassKilogramsPerSquareMeter[reviewerCellIndex];
        const bool newMeltingReplenishmentPassed =
            (warmedExtractedMass > reviewerSingleSixHourMass + 1.5) &&
            (warmedExtractedMass <= expectedStartMaxMeltMass[3] + 1.0e-5) &&
            (std::abs(warmedExtractedMass - warmedExpectedMaxMelt) / std::max(warmedExpectedMaxMelt, 1.0e-6) < 2.0e-3);

        // 12d. Isolated Rayleigh-Benard lower-mantle material replenishment vs same-temperature thermal-only control:
        //      Pre-deplete cell 4000 to 100 kg/m^2 (> F(1761.5284 K) * M_col ~= 53.6 kg/m^2) so resident upper-mantle
        //      melt remains identically zero even after convective warming to ~1761.5284 K. Any extracted crust
        //      therefore isolates physical fertile-mass inflow from thermal warming at the exact same temperature.
        constexpr double preDepletedCrustMassKilogramsPerSquareMeter = 100.0;
        const auto configurePreDepletedReviewerColumn = [&](engine::world::SimulationWorldState& targetWorld,
                                                            double initialUpperMantleTemperatureKelvin,
                                                            double initialLowerMantleTemperatureKelvin) {
            const auto& targetConfiguration = targetWorld.planetConfiguration.interiorConfiguration;
            const double depletedFelsicFraction = evaluateIndependentNearSolidusShawFelsic(1761.525250);
            const double depletedBulkDensity =
                interior::computeCrustBulkDensityKilogramsPerCubicMeter(targetConfiguration, depletedFelsicFraction);
            targetWorld.initialPlanetState.mantleTemperatureDeltaKelvin[reviewerCellIndex] =
                initialUpperMantleTemperatureKelvin - targetConfiguration.initialMantlePotentialTemperatureKelvin;
            targetWorld.initialPlanetState.lowerMantleTemperatureDeltaKelvin[reviewerCellIndex] =
                initialLowerMantleTemperatureKelvin - targetConfiguration.initialMantlePotentialTemperatureKelvin;
            targetWorld.initialPlanetState.broadUpperMantleDeltaKelvin[reviewerCellIndex] =
                (initialUpperMantleTemperatureKelvin - 30.0) -
                targetConfiguration.initialMantlePotentialTemperatureKelvin;
            targetWorld.initialPlanetState.chemicalCrustMassKilogramsPerSquareMeter[reviewerCellIndex] =
                preDepletedCrustMassKilogramsPerSquareMeter;
            targetWorld.initialPlanetState.chemicalCrustThicknessMeters[reviewerCellIndex] =
                preDepletedCrustMassKilogramsPerSquareMeter / depletedBulkDensity;
            targetWorld.initialPlanetState.crustFelsicFraction[reviewerCellIndex] = depletedFelsicFraction;
            targetWorld.initialPlanetState.crustBulkDensityKilogramsPerCubicMeter[reviewerCellIndex] = depletedBulkDensity;
            targetWorld.initialPlanetState.mantleSourceMassDeltaKilogramsPerSquareMeter[reviewerCellIndex] =
                -preDepletedCrustMassKilogramsPerSquareMeter;
            targetWorld.initialPlanetState.mantleFelsicMassDeltaKilogramsPerSquareMeter[reviewerCellIndex] =
                -(preDepletedCrustMassKilogramsPerSquareMeter * depletedFelsicFraction);
            targetWorld.initialPlanetState.upperMantleDepletedMeltMassKilogramsPerSquareMeter[reviewerCellIndex] = -1.0;
            targetWorld.initialPlanetState.upperMantleReplenishedFertileFraction[reviewerCellIndex] = 0.0;
            targetWorld.initialPlanetState.upperMantleReplenishedDepletedMeltMassKilogramsPerSquareMeter[reviewerCellIndex] = 0.0;
            targetWorld.currentPlanetState = targetWorld.initialPlanetState;
        };

        engine::world::SimulationWorldState immediateUpwellingWorld = buildNearSolidusWorld(true);
        configurePreDepletedReviewerColumn(immediateUpwellingWorld, 1761.525250, 2350.0);
        if (!runNearSolidusSchedule({sixHoursSeconds}, immediateUpwellingWorld)) {
            return false;
        }
        const auto& upwellingConfiguration = immediateUpwellingWorld.planetConfiguration.interiorConfiguration;
        const double immediateEndTemperatureKelvin =
            upwellingConfiguration.initialMantlePotentialTemperatureKelvin +
            immediateUpwellingWorld.currentPlanetState.mantleTemperatureDeltaKelvin[reviewerCellIndex];
        const double immediateLowerEndTemperatureKelvin =
            upwellingConfiguration.initialMantlePotentialTemperatureKelvin +
            immediateUpwellingWorld.currentPlanetState.lowerMantleTemperatureDeltaKelvin[reviewerCellIndex];
        const double immediateCrustMass =
            immediateUpwellingWorld.currentPlanetState.chemicalCrustMassKilogramsPerSquareMeter[reviewerCellIndex];
        const double immediateAddedMass = immediateCrustMass - preDepletedCrustMassKilogramsPerSquareMeter;
        const double upperLayerFraction =
            interior::computeActiveUpperMantleHeatCapacityFraction(upwellingConfiguration);
        const double lowerLayerFraction = 1.0 - upperLayerFraction;
        const double independentUpwelledFraction =
            (lowerLayerFraction / upperLayerFraction) *
            ((2350.0 - immediateLowerEndTemperatureKelvin) / (2350.0 - 1761.525250));
        const double expectedReplenishedMeltMass =
            evaluateIndependentNearSolidusKatzFraction(immediateEndTemperatureKelvin) *
            independentUpwelledFraction * initialSourceMass;
        const double immediateMassDrift =
            std::abs(immediateCrustMass +
                     immediateUpwellingWorld.currentPlanetState
                         .mantleSourceMassDeltaKilogramsPerSquareMeter[reviewerCellIndex]) /
            std::max(immediateCrustMass, 1.0);
        const double immediateFelsicMass =
            immediateCrustMass * immediateUpwellingWorld.currentPlanetState.crustFelsicFraction[reviewerCellIndex];
        const double immediateFelsicDrift =
            std::abs(immediateFelsicMass +
                     immediateUpwellingWorld.currentPlanetState
                         .mantleFelsicMassDeltaKilogramsPerSquareMeter[reviewerCellIndex]) /
            std::max(immediateFelsicMass, 1.0);

        // Same-temperature thermal-only control (convection disabled, starting slightly above immediateEndTemperatureKelvin
        // so its post-geothermal end temperature is >= immediateEndTemperatureKelvin with zero material inflow).
        engine::world::SimulationWorldState thermalOnlyControlWorld = buildNearSolidusWorld(false);
        configurePreDepletedReviewerColumn(
            thermalOnlyControlWorld,
            immediateEndTemperatureKelvin + 2.0e-7,
            immediateEndTemperatureKelvin + 2.0e-7
        );
        if (!runNearSolidusSchedule({sixHoursSeconds}, thermalOnlyControlWorld)) {
            return false;
        }
        const double controlEndTemperatureKelvin =
            thermalOnlyControlWorld.planetConfiguration.interiorConfiguration.initialMantlePotentialTemperatureKelvin +
            thermalOnlyControlWorld.currentPlanetState.mantleTemperatureDeltaKelvin[reviewerCellIndex];
        const double controlLidMeters =
            thermalOnlyControlWorld.currentPlanetState.crustThicknessMeters[reviewerCellIndex];
        const double controlAddedMass =
            thermalOnlyControlWorld.currentPlanetState.chemicalCrustMassKilogramsPerSquareMeter[reviewerCellIndex] -
            preDepletedCrustMassKilogramsPerSquareMeter;

        const bool convectiveReplenishmentPassed =
            (immediateEndTemperatureKelvin > 1761.525250 + 1.0e-4) &&
            (independentUpwelledFraction > 4.0e-6) &&
            (immediateAddedMass > 2.0e-4) &&
            (std::abs(immediateAddedMass - expectedReplenishedMeltMass) <= 1.0e-5) &&
            (controlEndTemperatureKelvin >= immediateEndTemperatureKelvin - 1.0e-7) &&
            (controlLidMeters > 5.0 + 1.0e-3) &&
            (controlAddedMass == 0.0) &&
            (immediateMassDrift < 1.0e-6) &&
            (immediateFelsicDrift < 1.0e-6);

        // 12e. Deferred extraction & authoritative source-state balance closure (exact reviewer P2 scenario):
        //      Stage 1: 6h upwelling with extraction paused (primaryCrustExtractionFraction = 0) -> fertile inflow
        //               persists in GPU upper-mantle state with zero crust added and identical end temperature.
        //      Stage 2: 6h with convection disabled and extraction restored -> lid grows, upper mantle cools slightly,
        //               and persisted fertile inflow extracts matching immediateAddedMass (~0.0002899 kg/m^2).
        //      Stage 3: 6h with convection still disabled -> zero double-extraction on an exhausted fertile pool.
        //      Stage 4: Partial multi-step deferred drain from Stage 1 (rate-limited across 3 steps + 4th closure step)
        //               verifying partial remainder persistence and exact cumulative + mass + energy closure.
        engine::world::SimulationWorldState deferredStage1World = buildNearSolidusWorld(true);
        const double defaultPrimaryExtractionFraction =
            deferredStage1World.planetConfiguration.interiorConfiguration.primaryCrustExtractionFraction;
        deferredStage1World.planetConfiguration.interiorConfiguration.primaryCrustExtractionFraction = 0.0;
        configurePreDepletedReviewerColumn(deferredStage1World, 1761.525250, 2350.0);
        if (!runNearSolidusSchedule({sixHoursSeconds}, deferredStage1World)) {
            return false;
        }
        const double stage1EndTemperatureKelvin =
            deferredStage1World.planetConfiguration.interiorConfiguration.initialMantlePotentialTemperatureKelvin +
            deferredStage1World.currentPlanetState.mantleTemperatureDeltaKelvin[reviewerCellIndex];
        const double stage1LidMeters =
            deferredStage1World.currentPlanetState.crustThicknessMeters[reviewerCellIndex];
        const double stage1AddedMass =
            deferredStage1World.currentPlanetState.chemicalCrustMassKilogramsPerSquareMeter[reviewerCellIndex] -
            preDepletedCrustMassKilogramsPerSquareMeter;
        const double stage1DepletedMeltMass =
            deferredStage1World.currentPlanetState
                .upperMantleDepletedMeltMassKilogramsPerSquareMeter[reviewerCellIndex];
        const double stage1ReplenishedFertileFraction =
            deferredStage1World.currentPlanetState.upperMantleReplenishedFertileFraction[reviewerCellIndex];
        const double expectedStage1DepletedMeltMass =
            preDepletedCrustMassKilogramsPerSquareMeter * (1.0 - independentUpwelledFraction);

        engine::world::SimulationWorldState deferredStage2World = buildNearSolidusWorld(false);
        deferredStage2World.planetConfiguration.interiorConfiguration.primaryCrustExtractionFraction =
            defaultPrimaryExtractionFraction;
        deferredStage2World.initialPlanetState = deferredStage1World.currentPlanetState;
        deferredStage2World.currentPlanetState = deferredStage2World.initialPlanetState;
        if (!runNearSolidusSchedule({sixHoursSeconds}, deferredStage2World)) {
            return false;
        }
        const double stage2EndTemperatureKelvin =
            deferredStage2World.planetConfiguration.interiorConfiguration.initialMantlePotentialTemperatureKelvin +
            deferredStage2World.currentPlanetState.mantleTemperatureDeltaKelvin[reviewerCellIndex];
        const double stage2LidMeters =
            deferredStage2World.currentPlanetState.crustThicknessMeters[reviewerCellIndex];
        const double stage2CrustMass =
            deferredStage2World.currentPlanetState.chemicalCrustMassKilogramsPerSquareMeter[reviewerCellIndex];
        const double deferredAddedMass = stage2CrustMass - preDepletedCrustMassKilogramsPerSquareMeter;
        const double stage2DepletedMeltMass =
            deferredStage2World.currentPlanetState
                .upperMantleDepletedMeltMassKilogramsPerSquareMeter[reviewerCellIndex];
        const double stage2ReplenishedFertileFraction =
            deferredStage2World.currentPlanetState.upperMantleReplenishedFertileFraction[reviewerCellIndex];
        const double stage2ReplenishedDepletedMeltMass =
            deferredStage2World.currentPlanetState
                .upperMantleReplenishedDepletedMeltMassKilogramsPerSquareMeter[reviewerCellIndex];

        engine::world::SimulationWorldState deferredStage3World = buildNearSolidusWorld(false);
        deferredStage3World.planetConfiguration.interiorConfiguration.primaryCrustExtractionFraction =
            defaultPrimaryExtractionFraction;
        deferredStage3World.initialPlanetState = deferredStage2World.currentPlanetState;
        deferredStage3World.currentPlanetState = deferredStage3World.initialPlanetState;
        if (!runNearSolidusSchedule({sixHoursSeconds}, deferredStage3World)) {
            return false;
        }
        const double stage3LidMeters =
            deferredStage3World.currentPlanetState.crustThicknessMeters[reviewerCellIndex];
        const double stage3CrustMass =
            deferredStage3World.currentPlanetState.chemicalCrustMassKilogramsPerSquareMeter[reviewerCellIndex];
        const double stage3AddedMass = stage3CrustMass - stage2CrustMass;
        const double stage3MassDrift =
            std::abs(stage3CrustMass +
                     deferredStage3World.currentPlanetState
                         .mantleSourceMassDeltaKilogramsPerSquareMeter[reviewerCellIndex]) /
            std::max(stage3CrustMass, 1.0);
        const double stage3FelsicMass =
            stage3CrustMass * deferredStage3World.currentPlanetState.crustFelsicFraction[reviewerCellIndex];
        const double stage3FelsicDrift =
            std::abs(stage3FelsicMass +
                     deferredStage3World.currentPlanetState
                         .mantleFelsicMassDeltaKilogramsPerSquareMeter[reviewerCellIndex]) /
            std::max(stage3FelsicMass, 1.0);

        // Partial multi-step deferred drain from Stage 1's persisted fertile state (2 rate-limited steps + full finish + closure).
        engine::world::SimulationWorldState partialDrainStep1World = buildNearSolidusWorld(false);
        partialDrainStep1World.planetConfiguration.interiorConfiguration.primaryCrustExtractionFraction = 1.0e-5;
        partialDrainStep1World.initialPlanetState = deferredStage1World.currentPlanetState;
        partialDrainStep1World.currentPlanetState = partialDrainStep1World.initialPlanetState;
        if (!runNearSolidusSchedule({sixHoursSeconds, sixHoursSeconds}, partialDrainStep1World)) {
            return false;
        }
        const double partialIntermediateAddedMass =
            partialDrainStep1World.currentPlanetState.chemicalCrustMassKilogramsPerSquareMeter[reviewerCellIndex] -
            preDepletedCrustMassKilogramsPerSquareMeter;
        const double partialIntermediateReplenishedFraction =
            partialDrainStep1World.currentPlanetState.upperMantleReplenishedFertileFraction[reviewerCellIndex];
        const double partialIntermediateReplenishedDepletedMass =
            partialDrainStep1World.currentPlanetState
                .upperMantleReplenishedDepletedMeltMassKilogramsPerSquareMeter[reviewerCellIndex];

        engine::world::SimulationWorldState partialDrainFinishWorld = buildNearSolidusWorld(false);
        partialDrainFinishWorld.planetConfiguration.interiorConfiguration.primaryCrustExtractionFraction =
            defaultPrimaryExtractionFraction;
        partialDrainFinishWorld.initialPlanetState = partialDrainStep1World.currentPlanetState;
        partialDrainFinishWorld.currentPlanetState = partialDrainFinishWorld.initialPlanetState;
        if (!runNearSolidusSchedule({sixHoursSeconds, sixHoursSeconds}, partialDrainFinishWorld)) {
            return false;
        }
        const double partialFinalCrustMass =
            partialDrainFinishWorld.currentPlanetState.chemicalCrustMassKilogramsPerSquareMeter[reviewerCellIndex];
        const double partialFinalAddedMass = partialFinalCrustMass - preDepletedCrustMassKilogramsPerSquareMeter;
        const double partialFinalReplenishedFraction =
            partialDrainFinishWorld.currentPlanetState.upperMantleReplenishedFertileFraction[reviewerCellIndex];
        const double partialFinalReplenishedDepletedMass =
            partialDrainFinishWorld.currentPlanetState
                .upperMantleReplenishedDepletedMeltMassKilogramsPerSquareMeter[reviewerCellIndex];
        const double partialFinalMassDrift =
            std::abs(partialFinalCrustMass +
                     partialDrainFinishWorld.currentPlanetState
                         .mantleSourceMassDeltaKilogramsPerSquareMeter[reviewerCellIndex]) /
            std::max(partialFinalCrustMass, 1.0);

        // Column energy conservation closure across deferred Stages 1 -> 3 (zero radiation, solar, and radiogenic forcing).
        const auto computeReviewerColumnEnergyJoulesPerSquareMeter = [&](const engine::world::SimulationWorldState& world,
                                                                         const planet::PlanetState& state) -> double {
            const auto& interiorConfiguration = world.planetConfiguration.interiorConfiguration;
            const auto primaryProperties = material::getMaterialProperties(state.primaryFluidMaterial);
            const double surfaceVolumetricHeatCapacity =
                primaryProperties.referenceDensityKilogramsPerCubicMeter *
                primaryProperties.specificHeatCapacityJoulesPerKilogramKelvin;
            const double mantleArealHeatCapacity =
                interior::computeMantleArealHeatCapacityJoulesPerSquareMeterKelvin(interiorConfiguration);
            const double upperMassFraction =
                interior::computeActiveUpperMantleHeatCapacityFraction(interiorConfiguration);
            const double lowerMassFraction = 1.0 - upperMassFraction;
            const double surfaceEnergy =
                surfaceVolumetricHeatCapacity * state.depthTemperatureProduct[reviewerCellIndex];
            const double mantleEnergy =
                mantleArealHeatCapacity *
                (interiorConfiguration.initialMantlePotentialTemperatureKelvin +
                 upperMassFraction * state.mantleTemperatureDeltaKelvin[reviewerCellIndex] +
                 lowerMassFraction * state.lowerMantleTemperatureDeltaKelvin[reviewerCellIndex]);
            return surfaceEnergy + mantleEnergy;
        };
        const double deferredInitialColumnEnergy =
            computeReviewerColumnEnergyJoulesPerSquareMeter(deferredStage1World, deferredStage1World.initialPlanetState);
        const double deferredFinalColumnEnergy =
            computeReviewerColumnEnergyJoulesPerSquareMeter(deferredStage3World, deferredStage3World.currentPlanetState);
        const double deferredColumnEnergyDrift =
            std::abs(deferredFinalColumnEnergy - deferredInitialColumnEnergy) /
            std::max(std::abs(deferredInitialColumnEnergy), 1.0);

        const bool deferredExtractionClosurePassed =
            (stage1AddedMass == 0.0) &&
            (std::abs(stage1EndTemperatureKelvin - immediateEndTemperatureKelvin) < 1.0e-7) &&
            (std::abs(stage1ReplenishedFertileFraction - independentUpwelledFraction) /
                 std::max(independentUpwelledFraction, 1.0e-12) < 1.0e-4) &&
            (std::abs(stage1DepletedMeltMass - expectedStage1DepletedMeltMass) < 1.0e-4) &&
            (stage2LidMeters > stage1LidMeters + 1.0e-3) &&
            (stage2EndTemperatureKelvin < stage1EndTemperatureKelvin) &&
            (deferredAddedMass > 2.0e-4) &&
            (std::abs(deferredAddedMass - immediateAddedMass) <= 1.0e-5) &&
            (std::abs(stage2ReplenishedFertileFraction - stage1ReplenishedFertileFraction) < 1.0e-12) &&
            (std::abs(stage2DepletedMeltMass - stage1DepletedMeltMass) < 1.0e-7) &&
            (std::abs(stage2ReplenishedDepletedMeltMass - deferredAddedMass) <= 1.0e-9) &&
            (stage2ReplenishedDepletedMeltMass <= expectedReplenishedMeltMass + 1.0e-9) &&
            (std::abs(stage2ReplenishedDepletedMeltMass - expectedReplenishedMeltMass) <= 1.0e-5) &&
            (stage3LidMeters > stage2LidMeters + 1.0e-3) &&
            (stage3AddedMass == 0.0) &&
            (partialIntermediateAddedMass > 0.25 * immediateAddedMass &&
             partialIntermediateAddedMass < 0.90 * immediateAddedMass) &&
            (std::abs(partialIntermediateReplenishedFraction - stage1ReplenishedFertileFraction) < 1.0e-12) &&
            (std::abs(partialIntermediateReplenishedDepletedMass - partialIntermediateAddedMass) <= 1.0e-9) &&
            (std::abs(partialFinalAddedMass - immediateAddedMass) <= 2.0e-5) &&
            (std::abs(partialFinalReplenishedFraction - stage1ReplenishedFertileFraction) < 1.0e-12) &&
            (std::abs(partialFinalReplenishedDepletedMass - partialFinalAddedMass) <= 1.0e-9) &&
            (partialFinalReplenishedDepletedMass <= expectedReplenishedMeltMass + 1.0e-9) &&
            (std::abs(partialFinalReplenishedDepletedMass - expectedReplenishedMeltMass) <= 1.0e-5) &&
            (stage3MassDrift < 1.0e-6) &&
            (stage3FelsicDrift < 1.0e-6) &&
            (partialFinalMassDrift < 1.0e-6) &&
            (deferredColumnEnergyDrift < 1.0e-9);

        // 12f. Post-extraction warming path-independence (exact reviewer P2 scenario):
        //      Compare Run A (extract during upwelling -> controlled warm to 1761.529750 K -> 6h no-convection extract)
        //      vs Run B (deferred extraction -> controlled warm to 1761.529750 K -> 6h no-convection extract).
        //      Both must end at identical temperature (~1761.529749852 K) and produce identical total extracted crust
        //      mass (~0.000473022 kg/m^2), with zero double-extraction on a subsequent 6h closure step.
        constexpr double controlledWarmingTemperatureKelvin = 1761.529750;
        const double immediateLidMeters =
            immediateUpwellingWorld.currentPlanetState.crustThicknessMeters[reviewerCellIndex];

        engine::world::SimulationWorldState warmedEarlyExtractWorld = buildNearSolidusWorld(false);
        warmedEarlyExtractWorld.planetConfiguration.interiorConfiguration.primaryCrustExtractionFraction =
            defaultPrimaryExtractionFraction;
        warmedEarlyExtractWorld.initialPlanetState = immediateUpwellingWorld.currentPlanetState;
        warmedEarlyExtractWorld.initialPlanetState.mantleTemperatureDeltaKelvin[reviewerCellIndex] =
            controlledWarmingTemperatureKelvin -
            warmedEarlyExtractWorld.planetConfiguration.interiorConfiguration.initialMantlePotentialTemperatureKelvin;
        warmedEarlyExtractWorld.currentPlanetState = warmedEarlyExtractWorld.initialPlanetState;
        const double warmedEarlyInitialColumnEnergy = computeReviewerColumnEnergyJoulesPerSquareMeter(
            warmedEarlyExtractWorld, warmedEarlyExtractWorld.initialPlanetState
        );
        if (!runNearSolidusSchedule({sixHoursSeconds}, warmedEarlyExtractWorld)) {
            return false;
        }
        const double warmedEarlyEndTemperatureKelvin =
            warmedEarlyExtractWorld.planetConfiguration.interiorConfiguration.initialMantlePotentialTemperatureKelvin +
            warmedEarlyExtractWorld.currentPlanetState.mantleTemperatureDeltaKelvin[reviewerCellIndex];
        const double warmedEarlyLidMeters =
            warmedEarlyExtractWorld.currentPlanetState.crustThicknessMeters[reviewerCellIndex];
        const double warmedEarlyCrustMass =
            warmedEarlyExtractWorld.currentPlanetState.chemicalCrustMassKilogramsPerSquareMeter[reviewerCellIndex];
        const double warmedEarlyTotalAddedMass =
            warmedEarlyCrustMass - preDepletedCrustMassKilogramsPerSquareMeter;
        const double warmedEarlySecondStepAddedMass = warmedEarlyCrustMass - immediateCrustMass;
        const double warmedEarlyReplenishedFraction =
            warmedEarlyExtractWorld.currentPlanetState.upperMantleReplenishedFertileFraction[reviewerCellIndex];
        const double warmedEarlyReplenishedDepletedMass =
            warmedEarlyExtractWorld.currentPlanetState
                .upperMantleReplenishedDepletedMeltMassKilogramsPerSquareMeter[reviewerCellIndex];
        const double warmedEarlyMassDrift =
            std::abs(warmedEarlyCrustMass +
                     warmedEarlyExtractWorld.currentPlanetState
                         .mantleSourceMassDeltaKilogramsPerSquareMeter[reviewerCellIndex]) /
            std::max(warmedEarlyCrustMass, 1.0);
        const double warmedEarlyFelsicMass =
            warmedEarlyCrustMass * warmedEarlyExtractWorld.currentPlanetState.crustFelsicFraction[reviewerCellIndex];
        const double warmedEarlyFelsicDrift =
            std::abs(warmedEarlyFelsicMass +
                     warmedEarlyExtractWorld.currentPlanetState
                         .mantleFelsicMassDeltaKilogramsPerSquareMeter[reviewerCellIndex]) /
            std::max(warmedEarlyFelsicMass, 1.0);
        const double warmedEarlyFinalColumnEnergy = computeReviewerColumnEnergyJoulesPerSquareMeter(
            warmedEarlyExtractWorld, warmedEarlyExtractWorld.currentPlanetState
        );
        const double warmedEarlyEnergyDrift =
            std::abs(warmedEarlyFinalColumnEnergy - warmedEarlyInitialColumnEnergy) /
            std::max(std::abs(warmedEarlyInitialColumnEnergy), 1.0);

        engine::world::SimulationWorldState warmedEarlyClosureWorld = buildNearSolidusWorld(false);
        warmedEarlyClosureWorld.planetConfiguration.interiorConfiguration.primaryCrustExtractionFraction =
            defaultPrimaryExtractionFraction;
        warmedEarlyClosureWorld.initialPlanetState = warmedEarlyExtractWorld.currentPlanetState;
        warmedEarlyClosureWorld.currentPlanetState = warmedEarlyClosureWorld.initialPlanetState;
        if (!runNearSolidusSchedule({sixHoursSeconds}, warmedEarlyClosureWorld)) {
            return false;
        }
        const double warmedEarlyClosureLidMeters =
            warmedEarlyClosureWorld.currentPlanetState.crustThicknessMeters[reviewerCellIndex];
        const double warmedEarlyClosureAddedMass =
            warmedEarlyClosureWorld.currentPlanetState.chemicalCrustMassKilogramsPerSquareMeter[reviewerCellIndex] -
            warmedEarlyCrustMass;

        engine::world::SimulationWorldState warmedDeferredWorld = buildNearSolidusWorld(false);
        warmedDeferredWorld.planetConfiguration.interiorConfiguration.primaryCrustExtractionFraction =
            defaultPrimaryExtractionFraction;
        warmedDeferredWorld.initialPlanetState = deferredStage1World.currentPlanetState;
        warmedDeferredWorld.initialPlanetState.mantleTemperatureDeltaKelvin[reviewerCellIndex] =
            controlledWarmingTemperatureKelvin -
            warmedDeferredWorld.planetConfiguration.interiorConfiguration.initialMantlePotentialTemperatureKelvin;
        warmedDeferredWorld.currentPlanetState = warmedDeferredWorld.initialPlanetState;
        if (!runNearSolidusSchedule({sixHoursSeconds}, warmedDeferredWorld)) {
            return false;
        }
        const double warmedDeferredEndTemperatureKelvin =
            warmedDeferredWorld.planetConfiguration.interiorConfiguration.initialMantlePotentialTemperatureKelvin +
            warmedDeferredWorld.currentPlanetState.mantleTemperatureDeltaKelvin[reviewerCellIndex];
        const double warmedDeferredLidMeters =
            warmedDeferredWorld.currentPlanetState.crustThicknessMeters[reviewerCellIndex];
        const double warmedDeferredCrustMass =
            warmedDeferredWorld.currentPlanetState.chemicalCrustMassKilogramsPerSquareMeter[reviewerCellIndex];
        const double warmedDeferredTotalAddedMass =
            warmedDeferredCrustMass - preDepletedCrustMassKilogramsPerSquareMeter;
        const double warmedDeferredReplenishedDepletedMass =
            warmedDeferredWorld.currentPlanetState
                .upperMantleReplenishedDepletedMeltMassKilogramsPerSquareMeter[reviewerCellIndex];
        const double expectedWarmedReplenishedMeltMass =
            evaluateIndependentNearSolidusKatzFraction(warmedEarlyEndTemperatureKelvin) *
            independentUpwelledFraction * initialSourceMass;
        const double warmedDeferredMassDrift =
            std::abs(warmedDeferredCrustMass +
                     warmedDeferredWorld.currentPlanetState
                         .mantleSourceMassDeltaKilogramsPerSquareMeter[reviewerCellIndex]) /
            std::max(warmedDeferredCrustMass, 1.0);
        const double warmedDeferredFelsicMass =
            warmedDeferredCrustMass * warmedDeferredWorld.currentPlanetState.crustFelsicFraction[reviewerCellIndex];
        const double warmedDeferredFelsicDrift =
            std::abs(warmedDeferredFelsicMass +
                     warmedDeferredWorld.currentPlanetState
                         .mantleFelsicMassDeltaKilogramsPerSquareMeter[reviewerCellIndex]) /
            std::max(warmedDeferredFelsicMass, 1.0);

        const bool postExtractionWarmingPathIndependentPassed =
            (std::abs(warmedEarlyEndTemperatureKelvin - warmedDeferredEndTemperatureKelvin) < 1.0e-7) &&
            (warmedEarlyLidMeters > immediateLidMeters + 1.0e-3) &&
            (warmedDeferredLidMeters > stage1LidMeters + 1.0e-3) &&
            (warmedEarlySecondStepAddedMass > 1.5e-4) &&
            (warmedEarlyTotalAddedMass > 4.0e-4) &&
            (std::abs(warmedEarlyTotalAddedMass - warmedDeferredTotalAddedMass) <= 1.0e-6) &&
            (std::abs(warmedEarlyTotalAddedMass - expectedWarmedReplenishedMeltMass) <= 1.0e-5) &&
            (std::abs(warmedEarlyReplenishedFraction - stage1ReplenishedFertileFraction) < 1.0e-12) &&
            (std::abs(warmedEarlyReplenishedDepletedMass - warmedDeferredReplenishedDepletedMass) < 1.0e-7) &&
            (warmedEarlyReplenishedDepletedMass <= expectedWarmedReplenishedMeltMass + 1.0e-9) &&
            (std::abs(warmedEarlyReplenishedDepletedMass - expectedWarmedReplenishedMeltMass) <= 1.0e-5) &&
            (std::abs(warmedEarlyReplenishedDepletedMass - warmedEarlyTotalAddedMass) <= 1.0e-9) &&
            (warmedEarlyClosureLidMeters > warmedEarlyLidMeters + 1.0e-3) &&
            (warmedEarlyClosureAddedMass == 0.0) &&
            (warmedEarlyMassDrift < 1.0e-6) &&
            (warmedEarlyFelsicDrift < 1.0e-6) &&
            (warmedDeferredMassDrift < 1.0e-6) &&
            (warmedDeferredFelsicDrift < 1.0e-6) &&
            (warmedEarlyEnergyDrift < 1.0e-9);

        // 12g. FP32 crust quantization & two-pool depletion closure (#95 review P2):
        //      At existing crustMass = 1,000,000 kg/m^2 (FP32 ULP = 0.0625 kg/m^2, half-ULP = 0.03125 kg/m^2),
        //      fixed temperature 1761.529750 K, convection disabled:
        //      - Repeated pulses below half-ULP (0.020 kg/m^2) and above half-ULP (0.040 kg/m^2) must leave
        //        crust, mantle source delta, and both melt-depletion pools strictly unchanged (0.0).
        //      - Repeated pulses below 1.5*ULP (0.080 kg/m^2) and above 1.5*ULP (0.100 kg/m^2) must extract
        //        exactly +0.0625 kg/m^2 on pulse 1 with exact closure across crust, mantle source, and pools,
        //        and 0.0 on pulse 2 — verified for replenished pool, resident pool, and combined two-pool split.
        constexpr double highCrustMassKilogramsPerSquareMeter = 1.0e6;
        constexpr double highCrustUnitInLastPlace = 0.0625;
        const double referenceBatchMeltFractionAtControlledTemp =
            evaluateIndependentNearSolidusKatzFraction(controlledWarmingTemperatureKelvin);
        const double referenceFullColumnEquilibriumMelt =
            referenceBatchMeltFractionAtControlledTemp * initialSourceMass;

        struct QuantizedPulseResult {
            double totalCrustAdded = 0.0;
            double totalSourceDeltaChange = 0.0;
            double totalResidentDepletionDelta = 0.0;
            double totalReplenishedDepletionDelta = 0.0;
            double finalPulseAdded = 0.0;
        };
        auto runQuantizedPulseScenario = [&](double residentSupplyKilogramsPerSquareMeter,
                                             double replenishedSupplyKilogramsPerSquareMeter,
                                             int pulseCount,
                                             QuantizedPulseResult& resultOut) -> bool {
            engine::world::SimulationWorldState scenarioWorld = buildNearSolidusWorld(false);
            scenarioWorld.planetConfiguration.interiorConfiguration.primaryCrustExtractionFraction =
                defaultPrimaryExtractionFraction;
            const auto& scenarioInterior = scenarioWorld.planetConfiguration.interiorConfiguration;
            constexpr double initialQuantizedFelsicFraction = 0.25;
            const double initialCrustDensity =
                interior::computeCrustBulkDensityKilogramsPerCubicMeter(scenarioInterior, initialQuantizedFelsicFraction);
            scenarioWorld.initialPlanetState.mantleTemperatureDeltaKelvin[reviewerCellIndex] =
                controlledWarmingTemperatureKelvin - scenarioInterior.initialMantlePotentialTemperatureKelvin;
            scenarioWorld.initialPlanetState.lowerMantleTemperatureDeltaKelvin[reviewerCellIndex] =
                controlledWarmingTemperatureKelvin - scenarioInterior.initialMantlePotentialTemperatureKelvin;
            scenarioWorld.initialPlanetState.crustThicknessMeters[reviewerCellIndex] = 5.0;
            scenarioWorld.initialPlanetState.chemicalCrustThicknessMeters[reviewerCellIndex] =
                highCrustMassKilogramsPerSquareMeter / initialCrustDensity;
            scenarioWorld.initialPlanetState.crustFelsicFraction[reviewerCellIndex] = initialQuantizedFelsicFraction;
            scenarioWorld.initialPlanetState.chemicalCrustMassKilogramsPerSquareMeter[reviewerCellIndex] =
                highCrustMassKilogramsPerSquareMeter;
            scenarioWorld.initialPlanetState.mantleSourceMassDeltaKilogramsPerSquareMeter[reviewerCellIndex] =
                -highCrustMassKilogramsPerSquareMeter;
            scenarioWorld.initialPlanetState.mantleFelsicMassDeltaKilogramsPerSquareMeter[reviewerCellIndex] =
                -(highCrustMassKilogramsPerSquareMeter * initialQuantizedFelsicFraction);

            const double replenishedFraction = (replenishedSupplyKilogramsPerSquareMeter > 0.0)
                ? std::clamp(replenishedSupplyKilogramsPerSquareMeter / referenceFullColumnEquilibriumMelt, 0.0, 0.5)
                : 0.0;
            const double residentFraction = 1.0 - replenishedFraction;
            const double residentPotential = residentFraction * referenceFullColumnEquilibriumMelt;
            const double initialResidentDepletedMass = (residentSupplyKilogramsPerSquareMeter > 0.0)
                ? std::max(0.0, residentPotential - residentSupplyKilogramsPerSquareMeter)
                : (residentPotential + 1.0e6);
            scenarioWorld.initialPlanetState.upperMantleReplenishedFertileFraction[reviewerCellIndex] =
                replenishedFraction;
            scenarioWorld.initialPlanetState.upperMantleDepletedMeltMassKilogramsPerSquareMeter[reviewerCellIndex] =
                initialResidentDepletedMass;
            scenarioWorld.initialPlanetState
                .upperMantleReplenishedDepletedMeltMassKilogramsPerSquareMeter[reviewerCellIndex] = 0.0;
            scenarioWorld.currentPlanetState = scenarioWorld.initialPlanetState;

            double previousCrustMass = highCrustMassKilogramsPerSquareMeter;
            resultOut = QuantizedPulseResult{};
            for (int pulseIndex = 0; pulseIndex < pulseCount; ++pulseIndex) {
                scenarioWorld.initialPlanetState = scenarioWorld.currentPlanetState;
                scenarioWorld.initialPlanetState.mantleTemperatureDeltaKelvin[reviewerCellIndex] =
                    controlledWarmingTemperatureKelvin - scenarioInterior.initialMantlePotentialTemperatureKelvin;
                scenarioWorld.currentPlanetState = scenarioWorld.initialPlanetState;
                if (!runNearSolidusSchedule({sixHoursSeconds}, scenarioWorld)) {
                    return false;
                }
                const double currentCrustMass =
                    scenarioWorld.currentPlanetState.chemicalCrustMassKilogramsPerSquareMeter[reviewerCellIndex];
                resultOut.finalPulseAdded = currentCrustMass - previousCrustMass;
                previousCrustMass = currentCrustMass;
            }
            resultOut.totalCrustAdded =
                scenarioWorld.currentPlanetState.chemicalCrustMassKilogramsPerSquareMeter[reviewerCellIndex] -
                highCrustMassKilogramsPerSquareMeter;
            resultOut.totalSourceDeltaChange =
                scenarioWorld.currentPlanetState.mantleSourceMassDeltaKilogramsPerSquareMeter[reviewerCellIndex] -
                (-highCrustMassKilogramsPerSquareMeter);
            resultOut.totalResidentDepletionDelta =
                scenarioWorld.currentPlanetState
                    .upperMantleDepletedMeltMassKilogramsPerSquareMeter[reviewerCellIndex] -
                initialResidentDepletedMass;
            resultOut.totalReplenishedDepletionDelta =
                scenarioWorld.currentPlanetState
                    .upperMantleReplenishedDepletedMeltMassKilogramsPerSquareMeter[reviewerCellIndex];
            return true;
        };

        QuantizedPulseResult replenishedBelowHalfStep{};
        QuantizedPulseResult replenishedAboveHalfStep{};
        QuantizedPulseResult replenishedBelowOneAndHalfStep{};
        QuantizedPulseResult replenishedAboveOneAndHalfStep{};
        QuantizedPulseResult residentBelowHalfStep{};
        QuantizedPulseResult residentAboveHalfStep{};
        QuantizedPulseResult residentBelowOneAndHalfStep{};
        QuantizedPulseResult residentAboveOneAndHalfStep{};
        QuantizedPulseResult combinedTwoPoolResult{};
        if (!runQuantizedPulseScenario(0.0, 0.020, 3, replenishedBelowHalfStep) ||
            !runQuantizedPulseScenario(0.0, 0.040, 3, replenishedAboveHalfStep) ||
            !runQuantizedPulseScenario(0.0, 0.080, 2, replenishedBelowOneAndHalfStep) ||
            !runQuantizedPulseScenario(0.0, 0.100, 2, replenishedAboveOneAndHalfStep) ||
            !runQuantizedPulseScenario(0.020, 0.0, 2, residentBelowHalfStep) ||
            !runQuantizedPulseScenario(0.040, 0.0, 2, residentAboveHalfStep) ||
            !runQuantizedPulseScenario(0.080, 0.0, 2, residentBelowOneAndHalfStep) ||
            !runQuantizedPulseScenario(0.100, 0.0, 2, residentAboveOneAndHalfStep) ||
            !runQuantizedPulseScenario(0.040, 0.040, 2, combinedTwoPoolResult)) {
            return false;
        }
        auto checkExactClosure = [](const QuantizedPulseResult& result,
                                    double expectedCrustAdded,
                                    double residentSupplyBound,
                                    double replenishedSupplyBound) -> bool {
            return (std::abs(result.totalCrustAdded - expectedCrustAdded) < 1.0e-9) &&
                   (std::abs(result.totalSourceDeltaChange + result.totalCrustAdded) < 1.0e-9) &&
                   (std::abs((result.totalResidentDepletionDelta + result.totalReplenishedDepletionDelta) -
                             result.totalCrustAdded) < 1.0e-6) &&
                   (result.totalResidentDepletionDelta >= -1.0e-9) &&
                   (result.totalReplenishedDepletionDelta >= -1.0e-9) &&
                   (result.totalResidentDepletionDelta <= residentSupplyBound + 1.0e-6) &&
                   (result.totalReplenishedDepletionDelta <= replenishedSupplyBound + 1.0e-6) &&
                   (result.finalPulseAdded == 0.0);
        };
        const bool quantizedClosurePassed =
            checkExactClosure(replenishedBelowHalfStep, 0.0, 0.0, 0.020) &&
            checkExactClosure(replenishedAboveHalfStep, 0.0, 0.0, 0.040) &&
            checkExactClosure(replenishedBelowOneAndHalfStep, highCrustUnitInLastPlace, 0.0, 0.080) &&
            checkExactClosure(replenishedAboveOneAndHalfStep, highCrustUnitInLastPlace, 0.0, 0.100) &&
            checkExactClosure(residentBelowHalfStep, 0.0, 0.020, 0.0) &&
            checkExactClosure(residentAboveHalfStep, 0.0, 0.040, 0.0) &&
            checkExactClosure(residentBelowOneAndHalfStep, highCrustUnitInLastPlace, 0.080, 0.0) &&
            checkExactClosure(residentAboveOneAndHalfStep, highCrustUnitInLastPlace, 0.100, 0.0) &&
            checkExactClosure(combinedTwoPoolResult, highCrustUnitInLastPlace, 0.040, 0.040) &&
            (combinedTwoPoolResult.totalResidentDepletionDelta > 0.020) &&
            (combinedTwoPoolResult.totalReplenishedDepletionDelta > 0.020);

        std::printf(
            "[test-gpu] #95 review P2 FP32 crust quantization (1e6 kg/m^2, ULP=0.0625): "
            "rep[0.020=+%.6f(D=%.6f) 0.040=+%.6f(D=%.6f) 0.080=+%.6f(D=%.6f) 0.100=+%.6f(D=%.6f)] | "
            "res[0.020=+%.6f(D=%.6f) 0.040=+%.6f(D=%.6f) 0.080=+%.6f(D=%.6f) 0.100=+%.6f(D=%.6f)] | "
            "mix080=+%.6f(Dres=%.6f Drep=%.6f)\n",
            replenishedBelowHalfStep.totalCrustAdded, replenishedBelowHalfStep.totalReplenishedDepletionDelta,
            replenishedAboveHalfStep.totalCrustAdded, replenishedAboveHalfStep.totalReplenishedDepletionDelta,
            replenishedBelowOneAndHalfStep.totalCrustAdded, replenishedBelowOneAndHalfStep.totalReplenishedDepletionDelta,
            replenishedAboveOneAndHalfStep.totalCrustAdded, replenishedAboveOneAndHalfStep.totalReplenishedDepletionDelta,
            residentBelowHalfStep.totalCrustAdded, residentBelowHalfStep.totalResidentDepletionDelta,
            residentAboveHalfStep.totalCrustAdded, residentAboveHalfStep.totalResidentDepletionDelta,
            residentBelowOneAndHalfStep.totalCrustAdded, residentBelowOneAndHalfStep.totalResidentDepletionDelta,
            residentAboveOneAndHalfStep.totalCrustAdded, residentAboveOneAndHalfStep.totalResidentDepletionDelta,
            combinedTwoPoolResult.totalCrustAdded,
            combinedTwoPoolResult.totalResidentDepletionDelta,
            combinedTwoPoolResult.totalReplenishedDepletionDelta
        );

        const bool nearSolidusLimitPassed =
            sweepPassed &&
            stagnantMultiStepBounded &&
            newMeltingReplenishmentPassed &&
            convectiveReplenishmentPassed &&
            deferredExtractionClosurePassed &&
            postExtractionWarmingPathIndependentPassed &&
            quantizedClosurePassed &&
            (maximumShawCompositionError < 1.0e-4) &&
            (maximumMassConservationDrift < 1.0e-6) &&
            (maximumFelsicConservationDrift < 1.0e-6);

        std::printf(
            "[test-gpu] #95 review P2 near-solidus melt limit (6h): 1761.525K=%.4f(max=%.4f) | "
            "1761.52505K=%.4f(max=%.4f) | 1761.52525K[1x6h=%.4f 6x1h=%.4f 2x6h=%.4f max=%.4f] | "
            "1761.5255K=%.4f(max=%.4f) | 1761.55K=%.4f(max=%.1f) | 1762K=%.4f | 1770K=%.4f | "
            "warmed=%.4f(max=%.4f) | rbIso=+%.6f(exp=+%.6f T=%.7fK) vs thermalCtrl=+%.6f(T=%.7fK) | "
            "deferred[s1=+%.6f phi=%.3e -> s2=+%.6f phi=%.3e Drep=%.6f -> s3=+%.6f | partial=+%.6f->+%.6f | E=%.2e M=%.2e/%.2e] | "
            "warmPath[early=+%.9f(+%.9f)->+%.6f Drep=%.9f(T=%.9fK) vs deferred=+%.9f Drep=%.9f(T=%.9fK) exp=+%.9f E=%.2e M=%.2e/%.2e] | "
            "shawErr=%.2e massDrift=%.2e/%.2e\n",
            measuredExtractedMass[0], expectedStartMaxMeltMass[0],
            measuredExtractedMass[1], expectedStartMaxMeltMass[1],
            reviewerSingleSixHourMass, reviewerSplitSixHourMass, reviewerDoubleSixHourMass, reviewerStartMaxMelt,
            measuredExtractedMass[3], expectedStartMaxMeltMass[3],
            measuredExtractedMass[4], expectedStartMaxMeltMass[4],
            measuredExtractedMass[5], measuredExtractedMass[6],
            warmedExtractedMass, warmedExpectedMaxMelt,
            immediateAddedMass, expectedReplenishedMeltMass, immediateEndTemperatureKelvin,
            controlAddedMass, controlEndTemperatureKelvin,
            stage1AddedMass, stage1ReplenishedFertileFraction,
            deferredAddedMass, stage2ReplenishedFertileFraction, stage2ReplenishedDepletedMeltMass, stage3AddedMass,
            partialIntermediateAddedMass, partialFinalAddedMass,
            deferredColumnEnergyDrift, stage3MassDrift, stage3FelsicDrift,
            warmedEarlyTotalAddedMass, warmedEarlySecondStepAddedMass, warmedEarlyClosureAddedMass,
            warmedEarlyReplenishedDepletedMass, warmedEarlyEndTemperatureKelvin,
            warmedDeferredTotalAddedMass, warmedDeferredReplenishedDepletedMass, warmedDeferredEndTemperatureKelvin,
            expectedWarmedReplenishedMeltMass, warmedEarlyEnergyDrift, warmedEarlyMassDrift, warmedEarlyFelsicDrift,
            maximumShawCompositionError, maximumMassConservationDrift, maximumFelsicConservationDrift
        );
        if (!nearSolidusLimitPassed) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#95 review P2 near-solidus melt limit: sweep=%s multi=%s warm=%s rbIso=%s deferred=%s warmPath=%s quant=%s shaw=%.2e drift=%.2e/%.2e)\n",
                sweepPassed ? "PASS" : "FAIL",
                stagnantMultiStepBounded ? "PASS" : "FAIL",
                newMeltingReplenishmentPassed ? "PASS" : "FAIL",
                convectiveReplenishmentPassed ? "PASS" : "FAIL",
                deferredExtractionClosurePassed ? "PASS" : "FAIL",
                postExtractionWarmingPathIndependentPassed ? "PASS" : "FAIL",
                quantizedClosurePassed ? "PASS" : "FAIL",
                maximumShawCompositionError,
                maximumMassConservationDrift,
                maximumFelsicConservationDrift
            );
            return false;
        }
    }

    // 11. Regression (#140): Physical mantle diffusivity must remain invariant across geological step lengths
    //     (1x1000y vs 10x100y vs monthly), configured diffusivity values (160 vs 80 m^2/s), and SCVT grid
    //     resolutions (440 km / 220 km / 110 km), conserving area-weighted heat and preserving coupled
    //     screened-Helmholtz broad lateral inhibition without artificial diffusivity capping.
    {
        constexpr double kJulianYearSeconds = 365.25 * 86400.0;
        constexpr double kDeepEpochStartSeconds = 10000.0 * kJulianYearSeconds;
        constexpr double kMillenniumSeconds = 1000.0 * kJulianYearSeconds;
        constexpr double kCenturySeconds = 100.0 * kJulianYearSeconds;

        auto configurePureMantleDiffusionWorld = [&](
            double targetSpacingKilometers,
            double upperDiffusivitySquareMetersPerSecond,
            double lowerDiffusivitySquareMetersPerSecond,
            double broadDiffusivitySquareMetersPerSecond
        ) -> engine::world::SimulationWorldState {
            engine::world::SimulationWorldState world = engine::world::createInitialSimulationWorld(42ULL);
            if (std::abs(targetSpacingKilometers - world.planetGrid.targetCellSpacingKilometers) > 1.0) {
                world.planetConfiguration.targetCellSpacingKilometers = targetSpacingKilometers;
                world.planetGrid = sphere::buildVoronoiSphereGrid(
                    targetSpacingKilometers,
                    world.planetConfiguration.planetRadiusMeters,
                    world.planetConfiguration.lloydRelaxationIterations
                );
                world.surfaceAnchor = engine::voxel::buildSurfaceAnchorAtDirection(
                    world.planetGrid, world.surfaceAnchor.anchorDirection
                );
            }
            world.planetConfiguration.surfaceGravityMetersPerSecondSquared = 0.0;
            world.planetConfiguration.enableRadiativeCoolingToSpace = false;
            world.planetConfiguration.astronomyConfiguration.enableSolarInsolation = false;
            world.planetConfiguration.initialWaveAmplitudeMeters = 0.0;
            world.planetConfiguration.initialTemperatureAnomalyKelvin = 0.0;

            auto& interiorConfiguration = world.planetConfiguration.interiorConfiguration;
            interiorConfiguration.enableInteriorGeothermalHeat = true;
            interiorConfiguration.enableRadiogenicDecay = false;
            interiorConfiguration.enableCrustalGrowth = false;
            interiorConfiguration.enableMantleConvectionAndPlumes = true;
            interiorConfiguration.enableDifferentiationAndIsostasy = false;
            interiorConfiguration.crustThermalConductivityWattsPerMeterKelvin = 0.0;
            interiorConfiguration.plumeHeatPipeReferenceConductanceWattsPerSquareMeterKelvin = 0.0;
            interiorConfiguration.rayleighBenardPlumeConductanceWattsPerSquareMeterKelvin = 0.0;
            interiorConfiguration.upperMantleInitialTemperatureOffsetKelvin = 0.0;
            interiorConfiguration.initialMantlePerturbationRmsKelvin = 0.0;
            interiorConfiguration.upperMantleLateralDiffusivitySquareMetersPerSecond =
                upperDiffusivitySquareMetersPerSecond;
            interiorConfiguration.lowerMantleLateralDiffusivitySquareMetersPerSecond =
                lowerDiffusivitySquareMetersPerSecond;
            interiorConfiguration.broadInhibitionDiffusivitySquareMetersPerSecond =
                broadDiffusivitySquareMetersPerSecond;

            world.initialPlanetState = planet::initializePlanetState(world.planetGrid, world.planetConfiguration);
            std::fill(
                world.initialPlanetState.mantleTemperatureDeltaKelvin.begin(),
                world.initialPlanetState.mantleTemperatureDeltaKelvin.end(),
                0.0
            );
            std::fill(
                world.initialPlanetState.lowerMantleTemperatureDeltaKelvin.begin(),
                world.initialPlanetState.lowerMantleTemperatureDeltaKelvin.end(),
                0.0
            );
            std::fill(
                world.initialPlanetState.broadUpperMantleDeltaKelvin.begin(),
                world.initialPlanetState.broadUpperMantleDeltaKelvin.end(),
                0.0
            );
            world.currentPlanetState = world.initialPlanetState;
            world.isSimulationPaused = true;
            engine::world::switchActiveViewMode(world, engine::camera::ViewMode::OrbitalGlobe);
            return world;
        };

        auto computeAreaWeightedIntegral = [](
            const sphere::VoronoiSphereGrid& grid,
            const std::vector<double>& fieldValues
        ) -> double {
            double integralSum = 0.0;
            for (std::uint32_t cellIndex = 0U; cellIndex < grid.totalCellCount; ++cellIndex) {
                integralSum += grid.cellAreasSquareMeters[cellIndex] * fieldValues[cellIndex];
            }
            return integralSum;
        };

        auto runPlanetOnlyWarpSequence = [&](
            engine::world::SimulationWorldState& world,
            double startSeconds,
            double totalDurationYears
        ) -> bool {
            world.elapsedSimulationSeconds = startSeconds;
            world.initialPlanetState.elapsedTimeSeconds = startSeconds;
            world.currentPlanetState = world.initialPlanetState;
            render::simulation::GpuSimulationEngine diffusionEngine;
            if (!diffusionEngine.initialize(graphicsDevice, world)) {
                return false;
            }
            advancePlanetOnlyWarpYears(graphicsDevice, diffusionEngine, world, totalDurationYears);
            const bool synced = diffusionEngine.syncCurrentPlanetStateBlocking(world);
            diffusionEngine.shutdown();
            return synced;
        };

        auto runJumpSequence = [&](
            engine::world::SimulationWorldState& world,
            double startSeconds,
            std::uint32_t jumpCount,
            double singleJumpDurationSeconds
        ) -> bool {
            world.elapsedSimulationSeconds = startSeconds;
            world.initialPlanetState.elapsedTimeSeconds = startSeconds;
            world.currentPlanetState = world.initialPlanetState;
            render::simulation::GpuSimulationEngine diffusionEngine;
            if (!diffusionEngine.initialize(graphicsDevice, world)) {
                return false;
            }
            for (std::uint32_t jumpIndex = 0U; jumpIndex < jumpCount; ++jumpIndex) {
                SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
                diffusionEngine.dispatchRadiativeTimeJump(commandBuffer, world, singleJumpDurationSeconds);
                SDL_SubmitGPUCommandBuffer(commandBuffer);
            }
            SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
            const bool synced = diffusionEngine.syncCurrentPlanetStateBlocking(world);
            diffusionEngine.shutdown();
            return synced;
        };

        // 11a. Exact #140 reproduction on default 110 km SCVT grid: +100 K lower-mantle single-cell anomaly,
        //      t = 10,000 -> 11,000 y, 1x1000y vs 10x100y at 160 m^2/s and diffusivity scaling 160 -> 80 m^2/s.
        constexpr std::uint32_t kAnomalyCellIndex = 0U;
        constexpr double kInitialAnomalyKelvin = 100.0;

        engine::world::SimulationWorldState singleMillenniumWorld =
            configurePureMantleDiffusionWorld(110.0, 0.0, 160.0, 0.0);
        singleMillenniumWorld.initialPlanetState.lowerMantleTemperatureDeltaKelvin[kAnomalyCellIndex] =
            kInitialAnomalyKelvin;
        const double initialHeatIntegral = computeAreaWeightedIntegral(
            singleMillenniumWorld.planetGrid,
            singleMillenniumWorld.initialPlanetState.lowerMantleTemperatureDeltaKelvin
        );

        engine::world::SimulationWorldState tenCenturiesWorld =
            configurePureMantleDiffusionWorld(110.0, 0.0, 160.0, 0.0);
        tenCenturiesWorld.initialPlanetState.lowerMantleTemperatureDeltaKelvin[kAnomalyCellIndex] =
            kInitialAnomalyKelvin;
        engine::world::SimulationWorldState halfDiffusivityWorld =
            configurePureMantleDiffusionWorld(110.0, 0.0, 80.0, 0.0);
        halfDiffusivityWorld.initialPlanetState.lowerMantleTemperatureDeltaKelvin[kAnomalyCellIndex] =
            kInitialAnomalyKelvin;

        if (!runJumpSequence(singleMillenniumWorld, kDeepEpochStartSeconds, 1U, kMillenniumSeconds) ||
            !runJumpSequence(tenCenturiesWorld, kDeepEpochStartSeconds, 10U, kCenturySeconds) ||
            !runJumpSequence(halfDiffusivityWorld, kDeepEpochStartSeconds, 1U, kMillenniumSeconds)) {
            return false;
        }

        const double singleMillenniumPeakKelvin =
            singleMillenniumWorld.currentPlanetState.lowerMantleTemperatureDeltaKelvin[kAnomalyCellIndex];
        const double tenCenturiesPeakKelvin =
            tenCenturiesWorld.currentPlanetState.lowerMantleTemperatureDeltaKelvin[kAnomalyCellIndex];
        const double halfDiffusivityPeakKelvin =
            halfDiffusivityWorld.currentPlanetState.lowerMantleTemperatureDeltaKelvin[kAnomalyCellIndex];

        double maximumPointwiseStepDifferenceKelvin = 0.0;
        for (std::uint32_t cellIndex = 0U; cellIndex < singleMillenniumWorld.planetGrid.totalCellCount; ++cellIndex) {
            maximumPointwiseStepDifferenceKelvin = std::max(
                maximumPointwiseStepDifferenceKelvin,
                std::abs(
                    singleMillenniumWorld.currentPlanetState.lowerMantleTemperatureDeltaKelvin[cellIndex] -
                    tenCenturiesWorld.currentPlanetState.lowerMantleTemperatureDeltaKelvin[cellIndex]
                )
            );
        }

        const double singleMillenniumConservationDrift =
            std::abs(
                computeAreaWeightedIntegral(
                    singleMillenniumWorld.planetGrid,
                    singleMillenniumWorld.currentPlanetState.lowerMantleTemperatureDeltaKelvin
                ) - initialHeatIntegral
            ) / std::max(std::abs(initialHeatIntegral), 1.0);
        const double tenCenturiesConservationDrift =
            std::abs(
                computeAreaWeightedIntegral(
                    tenCenturiesWorld.planetGrid,
                    tenCenturiesWorld.currentPlanetState.lowerMantleTemperatureDeltaKelvin
                ) - initialHeatIntegral
            ) / std::max(std::abs(initialHeatIntegral), 1.0);
        const double halfDiffusivityConservationDrift =
            std::abs(
                computeAreaWeightedIntegral(
                    halfDiffusivityWorld.planetGrid,
                    halfDiffusivityWorld.currentPlanetState.lowerMantleTemperatureDeltaKelvin
                ) - initialHeatIntegral
            ) / std::max(std::abs(initialHeatIntegral), 1.0);

        const double peakStepRelativeDifference =
            std::abs(singleMillenniumPeakKelvin - tenCenturiesPeakKelvin) /
            std::max(std::abs(tenCenturiesPeakKelvin), 1.0e-12);
        const double halfToFullDiffusivityPeakRatio =
            halfDiffusivityPeakKelvin / std::max(singleMillenniumPeakKelvin, 1.0e-12);

        // Analytic spherical-harmonic Dirac-delta peak on S^2: (A_0 * dT_0 / (4*pi*R^2)) * sum_{l>=0} (2l+1) exp(-kappa*l*(l+1)*t/R^2).
        const double planetRadiusMeters = singleMillenniumWorld.planetConfiguration.planetRadiusMeters;
        double analyticSphericalSum160 = 0.0;
        double analyticSphericalSum80 = 0.0;
        for (int degree = 0; degree <= 40; ++degree) {
            const double eigenvalue =
                static_cast<double>(degree * (degree + 1)) / (planetRadiusMeters * planetRadiusMeters);
            const double multiplicity = static_cast<double>(2 * degree + 1);
            analyticSphericalSum160 += multiplicity * std::exp(-160.0 * eigenvalue * kMillenniumSeconds);
            analyticSphericalSum80 += multiplicity * std::exp(-80.0 * eigenvalue * kMillenniumSeconds);
        }
        const double initialCellAreaFraction =
            singleMillenniumWorld.planetGrid.cellAreasSquareMeters[kAnomalyCellIndex] /
            singleMillenniumWorld.planetGrid.totalSurfaceAreaSquareMeters;
        const double analyticPeak160Kelvin = kInitialAnomalyKelvin * initialCellAreaFraction * analyticSphericalSum160;
        const double analyticPeak80Kelvin = kInitialAnomalyKelvin * initialCellAreaFraction * analyticSphericalSum80;
        const double analyticPeak160RelativeError =
            std::abs(singleMillenniumPeakKelvin - analyticPeak160Kelvin) / std::max(analyticPeak160Kelvin, 1.0e-12);
        const double analyticPeak80RelativeError =
            std::abs(halfDiffusivityPeakKelvin - analyticPeak80Kelvin) / std::max(analyticPeak80Kelvin, 1.0e-12);

        // 11b. Multi-resolution (440 km / 220 km / 110 km) and multi-step-length (1x1000y vs 10x100y vs 1200x1mo)
        //      verification against exact spherical harmonic Y_2^0 decay exp(-6 * kappa * t / R^2).
        const double resolutionSpacingsKilometers[3] = {440.0, 220.0, 110.0};
        double maximumResolutionAnalyticError = 0.0;
        double maximumResolutionStepDifference = 0.0;
        double maximumResolutionConservationDrift = 0.0;
        const double expectedMillenniumModeDecay =
            std::exp(-6.0 * 160.0 * kMillenniumSeconds / (planetRadiusMeters * planetRadiusMeters));
        const double expectedCenturyModeDecay =
            std::exp(-6.0 * 160.0 * kCenturySeconds / (planetRadiusMeters * planetRadiusMeters));

        auto measureLegendreTwoAmplitude = [](
            const sphere::VoronoiSphereGrid& grid,
            const std::vector<double>& fieldValues
        ) -> double {
            double numerator = 0.0;
            double denominator = 0.0;
            for (std::uint32_t cellIndex = 0U; cellIndex < grid.totalCellCount; ++cellIndex) {
                const double coordinateY = grid.cellDirections[cellIndex].coordinateY;
                const double modeValue = 0.5 * (3.0 * coordinateY * coordinateY - 1.0);
                const double area = grid.cellAreasSquareMeters[cellIndex];
                numerator += area * fieldValues[cellIndex] * modeValue;
                denominator += area * modeValue * modeValue;
            }
            return (denominator > 0.0) ? (numerator / denominator) : 0.0;
        };

        for (double spacingKilometers : resolutionSpacingsKilometers) {
            engine::world::SimulationWorldState resolutionSingleWorld =
                configurePureMantleDiffusionWorld(spacingKilometers, 0.0, 160.0, 0.0);
            const auto& grid = resolutionSingleWorld.planetGrid;
            for (std::uint32_t cellIndex = 0U; cellIndex < grid.totalCellCount; ++cellIndex) {
                const double coordinateY = grid.cellDirections[cellIndex].coordinateY;
                resolutionSingleWorld.initialPlanetState.lowerMantleTemperatureDeltaKelvin[cellIndex] =
                    50.0 * 0.5 * (3.0 * coordinateY * coordinateY - 1.0);
            }
            const double initialModeAmplitude = measureLegendreTwoAmplitude(
                grid, resolutionSingleWorld.initialPlanetState.lowerMantleTemperatureDeltaKelvin
            );
            const double initialModeHeatIntegral = computeAreaWeightedIntegral(
                grid, resolutionSingleWorld.initialPlanetState.lowerMantleTemperatureDeltaKelvin
            );
            engine::world::SimulationWorldState resolutionChunkedWorld =
                configurePureMantleDiffusionWorld(spacingKilometers, 0.0, 160.0, 0.0);
            engine::world::SimulationWorldState resolutionMonthlyWorld =
                configurePureMantleDiffusionWorld(spacingKilometers, 0.0, 160.0, 0.0);
            resolutionChunkedWorld.initialPlanetState.lowerMantleTemperatureDeltaKelvin =
                resolutionSingleWorld.initialPlanetState.lowerMantleTemperatureDeltaKelvin;
            resolutionMonthlyWorld.initialPlanetState.lowerMantleTemperatureDeltaKelvin =
                resolutionSingleWorld.initialPlanetState.lowerMantleTemperatureDeltaKelvin;

            if (!runJumpSequence(resolutionSingleWorld, kDeepEpochStartSeconds, 1U, kMillenniumSeconds) ||
                !runJumpSequence(resolutionChunkedWorld, kDeepEpochStartSeconds, 10U, kCenturySeconds) ||
                !runPlanetOnlyWarpSequence(resolutionMonthlyWorld, 0.0, 100.0)) {
                return false;
            }

            const double singleAmplitude = measureLegendreTwoAmplitude(
                grid, resolutionSingleWorld.currentPlanetState.lowerMantleTemperatureDeltaKelvin
            );
            const double chunkedAmplitude = measureLegendreTwoAmplitude(
                grid, resolutionChunkedWorld.currentPlanetState.lowerMantleTemperatureDeltaKelvin
            );
            const double monthlyAmplitude = measureLegendreTwoAmplitude(
                grid, resolutionMonthlyWorld.currentPlanetState.lowerMantleTemperatureDeltaKelvin
            );

            const double expectedSingleAmplitude = initialModeAmplitude * expectedMillenniumModeDecay;
            const double expectedMonthlyAmplitude = initialModeAmplitude * expectedCenturyModeDecay;
            maximumResolutionAnalyticError = std::max(
                maximumResolutionAnalyticError,
                std::abs(singleAmplitude - expectedSingleAmplitude) / std::max(std::abs(expectedSingleAmplitude), 1.0e-12)
            );
            maximumResolutionAnalyticError = std::max(
                maximumResolutionAnalyticError,
                std::abs(monthlyAmplitude - expectedMonthlyAmplitude) / std::max(std::abs(expectedMonthlyAmplitude), 1.0e-12)
            );
            maximumResolutionStepDifference = std::max(
                maximumResolutionStepDifference,
                std::abs(singleAmplitude - chunkedAmplitude) / std::max(std::abs(chunkedAmplitude), 1.0e-12)
            );
            const double finalHeatIntegral = computeAreaWeightedIntegral(
                grid, resolutionSingleWorld.currentPlanetState.lowerMantleTemperatureDeltaKelvin
            );
            const double normalizedDrift =
                std::abs(finalHeatIntegral - initialModeHeatIntegral) /
                (grid.totalSurfaceAreaSquareMeters * 50.0);
            maximumResolutionConservationDrift = std::max(maximumResolutionConservationDrift, normalizedDrift);
        }

        // 11c. Coupled Turing broad-inhibition lateral diffusion + Helmholtz relaxation step invariance
        //      (1x1000y vs 10x100y at default kappa_u=0.25, kappa_b=220, L_broad=1000 km on Y_2^0 mode).
        engine::world::SimulationWorldState broadSingleWorld =
            configurePureMantleDiffusionWorld(220.0, 0.25, 0.0, 220.0);
        for (std::uint32_t cellIndex = 0U; cellIndex < broadSingleWorld.planetGrid.totalCellCount; ++cellIndex) {
            const double coordinateY = broadSingleWorld.planetGrid.cellDirections[cellIndex].coordinateY;
            broadSingleWorld.initialPlanetState.mantleTemperatureDeltaKelvin[cellIndex] =
                40.0 * 0.5 * (3.0 * coordinateY * coordinateY - 1.0);
            broadSingleWorld.initialPlanetState.broadUpperMantleDeltaKelvin[cellIndex] = 0.0;
        }
        engine::world::SimulationWorldState broadChunkedWorld =
            configurePureMantleDiffusionWorld(220.0, 0.25, 0.0, 220.0);
        broadChunkedWorld.initialPlanetState.mantleTemperatureDeltaKelvin =
            broadSingleWorld.initialPlanetState.mantleTemperatureDeltaKelvin;
        broadChunkedWorld.initialPlanetState.broadUpperMantleDeltaKelvin =
            broadSingleWorld.initialPlanetState.broadUpperMantleDeltaKelvin;
        if (!runJumpSequence(broadSingleWorld, kDeepEpochStartSeconds, 1U, kMillenniumSeconds) ||
            !runJumpSequence(broadChunkedWorld, kDeepEpochStartSeconds, 10U, kCenturySeconds)) {
            return false;
        }
        const double broadSingleAmplitude = measureLegendreTwoAmplitude(
            broadSingleWorld.planetGrid, broadSingleWorld.currentPlanetState.broadUpperMantleDeltaKelvin
        );
        const double broadChunkedAmplitude = measureLegendreTwoAmplitude(
            broadChunkedWorld.planetGrid, broadChunkedWorld.currentPlanetState.broadUpperMantleDeltaKelvin
        );
        const double upperSingleAmplitude = measureLegendreTwoAmplitude(
            broadSingleWorld.planetGrid, broadSingleWorld.currentPlanetState.mantleTemperatureDeltaKelvin
        );
        const double broadToUpperRatio = broadSingleAmplitude / std::max(std::abs(upperSingleAmplitude), 1.0e-12);
        const double expectedScreenedHelmholtzRatio =
            1.0 / (1.0 + 6.0 * std::pow(1.0e6 / planetRadiusMeters, 2.0));
        const double broadStepRelativeDifference =
            std::abs(broadSingleAmplitude - broadChunkedAmplitude) /
            std::max(std::abs(broadChunkedAmplitude), 1.0e-12);

        const bool issue140Passed =
            (singleMillenniumPeakKelvin > 0.015 && singleMillenniumPeakKelvin < 0.030) &&
            (peakStepRelativeDifference < 1.0e-2) &&
            (maximumPointwiseStepDifferenceKelvin < 5.0e-4) &&
            (analyticPeak160RelativeError < 5.0e-2) &&
            (analyticPeak80RelativeError < 5.0e-2) &&
            (halfToFullDiffusivityPeakRatio > 1.85 && halfToFullDiffusivityPeakRatio < 2.15) &&
            (singleMillenniumConservationDrift < 1.0e-9) &&
            (tenCenturiesConservationDrift < 1.0e-9) &&
            (halfDiffusivityConservationDrift < 1.0e-9) &&
            (maximumResolutionAnalyticError < 1.0e-2) &&
            (maximumResolutionStepDifference < 5.0e-4) &&
            (maximumResolutionConservationDrift < 1.0e-9) &&
            (broadStepRelativeDifference < 1.0e-3) &&
            (std::abs(broadToUpperRatio - expectedScreenedHelmholtzRatio) < 2.0e-2);

        std::printf(
            "[test-gpu] #140 mantle diffusivity invariance: spike160(1x1ky=%.5fK vs 10x100y=%.5fK analytic=%.5fK rel=%.2e maxDiff=%.2eK) | "
            "spike80=%.5fK(analytic=%.5fK ratio=%.3f) | consDrift=%.2e/%.2e/%.2e | "
            "multiRes(440/220/110km analyticErr=%.2e stepDiff=%.2e cons=%.2e) | "
            "broadHelmholtz(ratio=%.4f exp=%.4f stepDiff=%.2e)\n",
            singleMillenniumPeakKelvin,
            tenCenturiesPeakKelvin,
            analyticPeak160Kelvin,
            peakStepRelativeDifference,
            maximumPointwiseStepDifferenceKelvin,
            halfDiffusivityPeakKelvin,
            analyticPeak80Kelvin,
            halfToFullDiffusivityPeakRatio,
            singleMillenniumConservationDrift,
            tenCenturiesConservationDrift,
            halfDiffusivityConservationDrift,
            maximumResolutionAnalyticError,
            maximumResolutionStepDifference,
            maximumResolutionConservationDrift,
            broadToUpperRatio,
            expectedScreenedHelmholtzRatio,
            broadStepRelativeDifference
        );
        if (!issue140Passed) {
            std::fprintf(stderr, "[test-gpu] FAILED (#140 mantle diffusivity invariance)\n");
            return false;
        }
    }

    // 12. Regression (#141): Piecewise enthalpy-regime geothermal exchange across isothermal melting/freezing
    //     plateaus (Water/Ice), finite-width silicate melting intervals (Peridotite), multi-regime phase crossings
    //     in both heating and cooling directions, finite mantle heat capacity, surface-domain parity, and exact
    //     two-way energy conservation (Voller, Cross & Markatos 1987).
    {
        constexpr double kJulianMonthSeconds = (365.25 * 86400.0) / 12.0;

        auto configureIsolatedGeothermalWorld = [&](
            material::MaterialIdentifier primaryFluidMaterial,
            double columnDepthMeters,
            double initialSpecificEnthalpyEquivalentKelvin,
            double initialMantleTemperatureKelvin,
            double minimumMantleTemperatureKelvin,
            double conductanceWattsPerSquareMeterKelvin,
            double mantleEffectiveThermalThicknessMeters
        ) -> engine::world::SimulationWorldState {
            engine::world::SimulationWorldState worldState = engine::world::createInitialSimulationWorld(141ULL);
            worldState.planetConfiguration.targetCellSpacingKilometers = 440.0;
            worldState.planetConfiguration.lloydRelaxationIterations = 8U;
            worldState.planetConfiguration.primaryFluidMaterial = primaryFluidMaterial;
            worldState.planetConfiguration.referenceFluidDepthMeters = columnDepthMeters;
            worldState.planetConfiguration.initialWaveAmplitudeMeters = 0.0;
            worldState.planetConfiguration.initialTemperatureAnomalyKelvin = 0.0;
            worldState.planetConfiguration.minimumTemperatureKelvin = 100.0;
            worldState.planetConfiguration.maximumTemperatureKelvin = 3500.0;
            worldState.planetConfiguration.enableRadiativeCoolingToSpace = false;
            worldState.planetConfiguration.astronomyConfiguration.enableSolarInsolation = false;

            auto& interiorConfiguration = worldState.planetConfiguration.interiorConfiguration;
            interiorConfiguration.enableInteriorGeothermalHeat = true;
            interiorConfiguration.enableRadiogenicDecay = false;
            interiorConfiguration.enableCrustalGrowth = false;
            interiorConfiguration.enableMantleConvectionAndPlumes = false;
            interiorConfiguration.enableDifferentiationAndIsostasy = false;
            interiorConfiguration.crustThermalConductivityWattsPerMeterKelvin = conductanceWattsPerSquareMeterKelvin;
            interiorConfiguration.convectiveBoundaryLayerMinimumThicknessMeters = 1.0;
            interiorConfiguration.initialCrustThicknessMeters = 0.0;
            interiorConfiguration.initialMantlePotentialTemperatureKelvin = initialMantleTemperatureKelvin;
            interiorConfiguration.minimumMantleTemperatureKelvin = minimumMantleTemperatureKelvin;
            if (mantleEffectiveThermalThicknessMeters > 0.0) {
                interiorConfiguration.mantleEffectiveThermalThicknessMeters = mantleEffectiveThermalThicknessMeters;
            }

            worldState.planetGrid = sphere::buildVoronoiSphereGrid(
                worldState.planetConfiguration.targetCellSpacingKilometers,
                worldState.planetConfiguration.planetRadiusMeters,
                worldState.planetConfiguration.lloydRelaxationIterations
            );
            worldState.surfaceAnchor = engine::voxel::buildSurfaceAnchorAtDirection(
                worldState.planetGrid, worldState.surfaceAnchor.anchorDirection
            );
            worldState.initialPlanetState =
                planet::initializePlanetState(worldState.planetGrid, worldState.planetConfiguration);

            const material::MaterialIdentifier thermodynamicMaterial =
                material::resolveThermodynamicMaterialIdentifier(primaryFluidMaterial);
            const auto thermodynamicProperties = material::getMaterialProperties(thermodynamicMaterial);
            const auto equilibriumState = material::equilibratePhaseFromEnthalpy(
                initialSpecificEnthalpyEquivalentKelvin, thermodynamicMaterial
            );
            const double volumetricHeatCapacity =
                thermodynamicProperties.referenceDensityKilogramsPerCubicMeter *
                thermodynamicProperties.specificHeatCapacityJoulesPerKilogramKelvin;
            double totalDepthEnthalpyVolume = 0.0;
            for (std::uint32_t cellIndex = 0U; cellIndex < worldState.planetGrid.totalCellCount; ++cellIndex) {
                worldState.initialPlanetState.fluidDepthMeters[cellIndex] = columnDepthMeters;
                worldState.initialPlanetState.depthTemperatureProduct[cellIndex] =
                    columnDepthMeters * initialSpecificEnthalpyEquivalentKelvin;
                worldState.initialPlanetState.temperatureKelvin[cellIndex] = equilibriumState.temperatureKelvin;
                worldState.initialPlanetState.solidFraction[cellIndex] = equilibriumState.solidFraction;
                worldState.initialPlanetState.cellMaterialIdentifiers[cellIndex] =
                    equilibriumState.effectiveMaterialIdentifier;
                worldState.initialPlanetState.crustThicknessMeters[cellIndex] = 0.0;
                worldState.initialPlanetState.mantleTemperatureDeltaKelvin[cellIndex] = 0.0;
                totalDepthEnthalpyVolume +=
                    worldState.planetGrid.cellAreasSquareMeters[cellIndex] *
                    columnDepthMeters * initialSpecificEnthalpyEquivalentKelvin;
            }
            worldState.initialPlanetState.initialTotalThermalEnergyJoules =
                totalDepthEnthalpyVolume * volumetricHeatCapacity;
            worldState.currentPlanetState = worldState.initialPlanetState;
            worldState.isSimulationPaused = true;
            engine::world::switchActiveViewMode(worldState, engine::camera::ViewMode::OrbitalGlobe);
            return worldState;
        };

        auto runGeothermalJumpSteps = [&](
            engine::world::SimulationWorldState& worldState,
            std::uint32_t jumpStepCount,
            double singleStepDurationSeconds
        ) -> bool {
            render::simulation::GpuSimulationEngine simulationEngine;
            if (!simulationEngine.initialize(graphicsDevice, worldState)) {
                return false;
            }
            for (std::uint32_t stepIndex = 0U; stepIndex < jumpStepCount; ++stepIndex) {
                SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
                simulationEngine.dispatchRadiativeTimeJump(commandBuffer, worldState, singleStepDurationSeconds);
                SDL_SubmitGPUCommandBuffer(commandBuffer);
            }
            SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
            const bool synced = simulationEngine.syncCurrentPlanetStateBlocking(worldState);
            simulationEngine.shutdown();
            return synced;
        };

        // 12a. Exact #141 Water isothermal plateau reproduction:
        //      1 m Water, 50% ice at 273.15 K, mantle 274 K, conductance 3 W/(m^2*K), 1 Julian month.
        //      Analytic: 6.706 MJ/m^2 transferred, 47.985% ice remaining, 273.15 K unchanged.
        const auto waterProperties = material::getMaterialProperties(material::MaterialIdentifier::Water);
        const double waterSolidusEnthalpy =
            material::computeSolidusSpecificEnthalpyEquivalentKelvin(material::MaterialIdentifier::Water);
        const double waterLiquidusEnthalpy =
            material::computeLiquidusSpecificEnthalpyEquivalentKelvin(material::MaterialIdentifier::Water);
        const double waterHalfIceEnthalpy = 0.5 * (waterSolidusEnthalpy + waterLiquidusEnthalpy);
        const double waterVolumetricHeatCapacity =
            waterProperties.referenceDensityKilogramsPerCubicMeter *
            waterProperties.specificHeatCapacityJoulesPerKilogramKelvin;
        const double waterTotalLatentJoulesPerSquareMeter =
            1.0 * waterProperties.referenceDensityKilogramsPerCubicMeter *
            waterProperties.latentHeatFusionJoulesPerKilogram;

        engine::world::SimulationWorldState waterSingleStepWorld = configureIsolatedGeothermalWorld(
            material::MaterialIdentifier::Water, 1.0, waterHalfIceEnthalpy, 274.0, 200.0, 3.0, -1.0
        );
        engine::world::SimulationWorldState waterTwoHalfMonthWorld = configureIsolatedGeothermalWorld(
            material::MaterialIdentifier::Water, 1.0, waterHalfIceEnthalpy, 274.0, 200.0, 3.0, -1.0
        );
        engine::world::SimulationWorldState waterThirtyTwoStepWorld = configureIsolatedGeothermalWorld(
            material::MaterialIdentifier::Water, 1.0, waterHalfIceEnthalpy, 274.0, 200.0, 3.0, -1.0
        );
        if (!runGeothermalJumpSteps(waterSingleStepWorld, 1U, kJulianMonthSeconds) ||
            !runGeothermalJumpSteps(waterTwoHalfMonthWorld, 2U, 0.5 * kJulianMonthSeconds) ||
            !runGeothermalJumpSteps(waterThirtyTwoStepWorld, 32U, kJulianMonthSeconds / 32.0)) {
            return false;
        }

        // Also verify landed SurfaceVoxels D0 parity on the exact #141 Water plateau fixture.
        engine::world::SimulationWorldState waterSurfaceWorld = configureIsolatedGeothermalWorld(
            material::MaterialIdentifier::Water, 1.0, waterHalfIceEnthalpy, 274.0, 200.0, 3.0, -1.0
        );
        engine::world::switchActiveViewMode(waterSurfaceWorld, engine::camera::ViewMode::SurfaceVoxels);
        double surfaceCenterTransferredMegajoulesPerSquareMeter = 0.0;
        double surfaceCenterSolidFraction = 0.0;
        double surfaceCenterTemperatureKelvin = 0.0;
        {
            render::simulation::GpuSimulationEngine surfaceSimulationEngine;
            if (!surfaceSimulationEngine.initialize(graphicsDevice, waterSurfaceWorld)) {
                return false;
            }
            {
                SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
                surfaceSimulationEngine.dispatchRadiativeTimeJump(commandBuffer, waterSurfaceWorld, kJulianMonthSeconds);
                SDL_SubmitGPUCommandBuffer(commandBuffer);
                SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
            }
            std::vector<engine::gpu::GpuSurfaceCellState> surfaceStates;
            const bool downloaded = surfaceSimulationEngine.downloadActiveSurfaceStates(surfaceStates);
            surfaceSimulationEngine.shutdown();
            if (!downloaded) {
                return false;
            }
            const auto& centerCell = surfaceStates[flatSurfaceIndex(0U, 256U, 256U)];
            const double centerSpecificEnthalpy =
                (static_cast<double>(centerCell.depthTemperatureProduct) +
                 static_cast<double>(centerCell.depthTemperatureProductLow)) /
                std::max(static_cast<double>(centerCell.fluidDepthMeters), 1.0e-3);
            surfaceCenterTransferredMegajoulesPerSquareMeter =
                ((centerSpecificEnthalpy - waterHalfIceEnthalpy) * waterVolumetricHeatCapacity) * 1.0e-6;
            surfaceCenterSolidFraction = static_cast<double>(centerCell.solidFraction);
            surfaceCenterTemperatureKelvin = static_cast<double>(centerCell.temperatureKelvin);
        }

        const double defaultMantleArealHeatCapacity =
            interior::computeMantleArealHeatCapacityJoulesPerSquareMeterKelvin(
                waterSingleStepWorld.planetConfiguration.interiorConfiguration
            );
        const double analyticWaterExchangeJoulesPerSquareMeter =
            defaultMantleArealHeatCapacity * (274.0 - 273.15) *
            (-std::expm1((-3.0 * kJulianMonthSeconds) / defaultMantleArealHeatCapacity));
        const double analyticWaterExchangeMegajoulesPerSquareMeter =
            analyticWaterExchangeJoulesPerSquareMeter * 1.0e-6;
        const double analyticWaterRemainingIceFraction =
            0.5 - (analyticWaterExchangeJoulesPerSquareMeter / waterTotalLatentJoulesPerSquareMeter);

        auto measureMeanTransferredMegajoulesPerSquareMeter = [](
            const engine::world::SimulationWorldState& worldState
        ) -> double {
            return (worldState.latestPlanetDiagnostics.totalThermalEnergyJoules -
                    worldState.initialPlanetState.initialTotalThermalEnergyJoules) /
                   (worldState.planetGrid.totalSurfaceAreaSquareMeters * 1.0e6);
        };

        const double waterSingleMegajoules = measureMeanTransferredMegajoulesPerSquareMeter(waterSingleStepWorld);
        const double waterTwoHalfMegajoules = measureMeanTransferredMegajoulesPerSquareMeter(waterTwoHalfMonthWorld);
        const double waterThirtyTwoMegajoules = measureMeanTransferredMegajoulesPerSquareMeter(waterThirtyTwoStepWorld);
        const double waterSingleIceFraction = waterSingleStepWorld.latestPlanetDiagnostics.meanSolidFraction;
        const double waterThirtyTwoIceFraction = waterThirtyTwoStepWorld.latestPlanetDiagnostics.meanSolidFraction;
        const double waterSingleBudgetDrift =
            std::abs(waterSingleStepWorld.latestPlanetDiagnostics.relativeEnergyBudgetDrift);
        const double waterSingleSurfaceNormalizedDrift =
            std::abs(computeSurfaceNormalizedBudgetResidual(waterSingleStepWorld));
        const double waterThirtyTwoSurfaceNormalizedDrift =
            std::abs(computeSurfaceNormalizedBudgetResidual(waterThirtyTwoStepWorld));

        const bool waterPlateauPassed =
            std::abs(waterSingleMegajoules - analyticWaterExchangeMegajoulesPerSquareMeter) /
                analyticWaterExchangeMegajoulesPerSquareMeter < 1.0e-4 &&
            std::abs(waterTwoHalfMegajoules - analyticWaterExchangeMegajoulesPerSquareMeter) /
                analyticWaterExchangeMegajoulesPerSquareMeter < 1.0e-4 &&
            std::abs(waterThirtyTwoMegajoules - analyticWaterExchangeMegajoulesPerSquareMeter) /
                analyticWaterExchangeMegajoulesPerSquareMeter < 1.0e-4 &&
            std::abs(surfaceCenterTransferredMegajoulesPerSquareMeter - analyticWaterExchangeMegajoulesPerSquareMeter) /
                analyticWaterExchangeMegajoulesPerSquareMeter < 1.0e-4 &&
            std::abs(waterSingleMegajoules - waterThirtyTwoMegajoules) /
                analyticWaterExchangeMegajoulesPerSquareMeter < 1.0e-4 &&
            std::abs(waterSingleIceFraction - analyticWaterRemainingIceFraction) < 1.0e-4 &&
            std::abs(waterThirtyTwoIceFraction - analyticWaterRemainingIceFraction) < 1.0e-4 &&
            std::abs(surfaceCenterSolidFraction - analyticWaterRemainingIceFraction) < 1.0e-4 &&
            std::abs(waterSingleStepWorld.latestPlanetDiagnostics.meanTemperatureKelvin - 273.15) < 1.0e-3 &&
            std::abs(surfaceCenterTemperatureKelvin - 273.15) < 1.0e-3 &&
            waterSingleBudgetDrift < 1.0e-10 &&
            waterSingleSurfaceNormalizedDrift < 1.0e-7 &&
            waterThirtyTwoSurfaceNormalizedDrift < 1.0e-7;

        // 12b. Finite mantle capacity on isothermal plateau (mantle cools significantly with C_mantle alone,
        //      and lacks sufficient energy to melt all ice, staying strictly on the 273.15 K plateau).
        constexpr double kSmallMantleThicknessMeters = 10.0;
        constexpr double kFiniteMantleDurationSeconds = 10.0 * 86400.0;
        engine::world::SimulationWorldState finiteMantleSingleWorld = configureIsolatedGeothermalWorld(
            material::MaterialIdentifier::Water, 1.0, waterHalfIceEnthalpy, 276.0, 200.0, 30.0,
            kSmallMantleThicknessMeters
        );
        engine::world::SimulationWorldState finiteMantleChunkedWorld = configureIsolatedGeothermalWorld(
            material::MaterialIdentifier::Water, 1.0, waterHalfIceEnthalpy, 276.0, 200.0, 30.0,
            kSmallMantleThicknessMeters
        );
        if (!runGeothermalJumpSteps(finiteMantleSingleWorld, 1U, kFiniteMantleDurationSeconds) ||
            !runGeothermalJumpSteps(finiteMantleChunkedWorld, 20U, kFiniteMantleDurationSeconds / 20.0)) {
            return false;
        }
        const double smallMantleArealHeatCapacity =
            interior::computeMantleArealHeatCapacityJoulesPerSquareMeterKelvin(
                finiteMantleSingleWorld.planetConfiguration.interiorConfiguration
            );
        const double analyticFiniteMantleExchangeJoules =
            smallMantleArealHeatCapacity * (276.0 - 273.15) *
            (-std::expm1((-30.0 * kFiniteMantleDurationSeconds) / smallMantleArealHeatCapacity));
        const double analyticFiniteMantleTemperatureKelvin =
            276.0 - (analyticFiniteMantleExchangeJoules / smallMantleArealHeatCapacity);
        const double finiteMantleSingleMegajoules =
            measureMeanTransferredMegajoulesPerSquareMeter(finiteMantleSingleWorld);
        const double finiteMantleChunkedMegajoules =
            measureMeanTransferredMegajoulesPerSquareMeter(finiteMantleChunkedWorld);
        const auto& finiteMantleDiagnostics = finiteMantleSingleWorld.latestPlanetDiagnostics;
        // The one-layer fixture starts uniform and every column exchanges the same heat.
        constexpr double finiteMantleTemperatureToleranceKelvin = 1.0e-3;
        const bool singleLayerTemperaturePassed =
            std::abs(finiteMantleDiagnostics.minimumUpperMantleTemperatureKelvin -
                     analyticFiniteMantleTemperatureKelvin) < finiteMantleTemperatureToleranceKelvin &&
            std::abs(finiteMantleDiagnostics.maximumUpperMantleTemperatureKelvin -
                     analyticFiniteMantleTemperatureKelvin) < finiteMantleTemperatureToleranceKelvin &&
            std::abs(finiteMantleDiagnostics.meanWholeMantleTemperatureKelvin -
                     analyticFiniteMantleTemperatureKelvin) < finiteMantleTemperatureToleranceKelvin;
        const bool finiteMantlePassed =
            std::abs(finiteMantleSingleMegajoules - analyticFiniteMantleExchangeJoules * 1.0e-6) /
                (analyticFiniteMantleExchangeJoules * 1.0e-6) < 1.0e-4 &&
            std::abs(finiteMantleSingleMegajoules - finiteMantleChunkedMegajoules) /
                (analyticFiniteMantleExchangeJoules * 1.0e-6) < 1.0e-4 &&
            singleLayerTemperaturePassed &&
            std::abs(finiteMantleSingleWorld.latestPlanetDiagnostics.meanTemperatureKelvin - 273.15) < 1.0e-3 &&
            std::abs(finiteMantleSingleWorld.latestPlanetDiagnostics.relativeEnergyBudgetDrift) < 1.0e-10 &&
            std::abs(computeSurfaceNormalizedBudgetResidual(finiteMantleSingleWorld)) < 1.0e-7;

        // 12c. Multi-regime phase-boundary crossings on sharp Water/Ice transition in BOTH directions:
        //      Heating: Solid Ice (268.15 K) -> Isothermal Plateau -> Liquid Water (mantle 300 K, G=30, 7 days).
        //      Cooling: Liquid Water (280.15 K) -> Isothermal Plateau -> Solid Ice (mantle 240 K, G=30, 6 days).
        const double waterSolidHeatCapacityRatio =
            material::computeSolidSpecificHeatCapacityRatio(material::MaterialIdentifier::Water);
        const double waterSolidArealHeatCapacity = waterVolumetricHeatCapacity * waterSolidHeatCapacityRatio;
        const double waterLiquidArealHeatCapacity = waterVolumetricHeatCapacity;
        const double waterSolidReducedHeatCapacity =
            waterSolidArealHeatCapacity / (1.0 + waterSolidArealHeatCapacity / defaultMantleArealHeatCapacity);
        const double waterLiquidReducedHeatCapacity =
            waterLiquidArealHeatCapacity / (1.0 + waterLiquidArealHeatCapacity / defaultMantleArealHeatCapacity);

        // Heating crossing: Solid 268.15 K -> Plateau -> Liquid.
        constexpr double kHeatingCrossDurationSeconds = 7.0 * 86400.0;
        const double initialColdIceEnthalpy =
            material::computeSpecificEnthalpyEquivalentKelvin(268.15, material::MaterialIdentifier::Ice);
        engine::world::SimulationWorldState heatCrossSingleWorld = configureIsolatedGeothermalWorld(
            material::MaterialIdentifier::Ice, 1.0, initialColdIceEnthalpy, 300.0, 200.0, 30.0, -1.0
        );
        engine::world::SimulationWorldState heatCrossChunkedWorld = configureIsolatedGeothermalWorld(
            material::MaterialIdentifier::Ice, 1.0, initialColdIceEnthalpy, 300.0, 200.0, 30.0, -1.0
        );
        if (!runGeothermalJumpSteps(heatCrossSingleWorld, 1U, kHeatingCrossDurationSeconds) ||
            !runGeothermalJumpSteps(heatCrossChunkedWorld, 28U, kHeatingCrossDurationSeconds / 28.0)) {
            return false;
        }
        const double heatSolidStageEnergy = waterSolidArealHeatCapacity * (273.15 - 268.15);
        const double heatSolidFraction = heatSolidStageEnergy / (waterSolidReducedHeatCapacity * (300.0 - 268.15));
        const double heatSolidDuration =
            -(waterSolidReducedHeatCapacity / 30.0) * std::log1p(-heatSolidFraction);
        const double heatContrastAfterSolid = (300.0 - 268.15) * (1.0 - heatSolidFraction);
        const double heatPlateauFraction =
            waterTotalLatentJoulesPerSquareMeter / (defaultMantleArealHeatCapacity * heatContrastAfterSolid);
        const double heatPlateauDuration =
            -(defaultMantleArealHeatCapacity / 30.0) * std::log1p(-heatPlateauFraction);
        const double heatContrastAfterPlateau = heatContrastAfterSolid * (1.0 - heatPlateauFraction);
        const double heatRemainingLiquidDuration =
            kHeatingCrossDurationSeconds - heatSolidDuration - heatPlateauDuration;
        const double heatLiquidStageEnergy =
            waterLiquidReducedHeatCapacity * heatContrastAfterPlateau *
            (-std::expm1((-30.0 * heatRemainingLiquidDuration) / waterLiquidReducedHeatCapacity));
        const double analyticHeatCrossFinalTemperatureKelvin =
            273.15 + (heatLiquidStageEnergy / waterLiquidArealHeatCapacity);

        // Cooling crossing: Liquid 280.15 K -> Plateau -> Solid.
        constexpr double kCoolingCrossDurationSeconds = 6.0 * 86400.0;
        const double initialWarmWaterEnthalpy =
            material::computeSpecificEnthalpyEquivalentKelvin(280.15, material::MaterialIdentifier::Water);
        engine::world::SimulationWorldState coolCrossSingleWorld = configureIsolatedGeothermalWorld(
            material::MaterialIdentifier::Water, 1.0, initialWarmWaterEnthalpy, 240.0, 200.0, 30.0, -1.0
        );
        engine::world::SimulationWorldState coolCrossChunkedWorld = configureIsolatedGeothermalWorld(
            material::MaterialIdentifier::Water, 1.0, initialWarmWaterEnthalpy, 240.0, 200.0, 30.0, -1.0
        );
        if (!runGeothermalJumpSteps(coolCrossSingleWorld, 1U, kCoolingCrossDurationSeconds) ||
            !runGeothermalJumpSteps(coolCrossChunkedWorld, 24U, kCoolingCrossDurationSeconds / 24.0)) {
            return false;
        }
        const double coolLiquidStageEnergy = waterLiquidArealHeatCapacity * (280.15 - 273.15);
        const double coolLiquidFraction = coolLiquidStageEnergy / (waterLiquidReducedHeatCapacity * (280.15 - 240.0));
        const double coolLiquidDuration =
            -(waterLiquidReducedHeatCapacity / 30.0) * std::log1p(-coolLiquidFraction);
        const double coolContrastAfterLiquid = (280.15 - 240.0) * (1.0 - coolLiquidFraction);
        const double coolPlateauFraction =
            waterTotalLatentJoulesPerSquareMeter / (defaultMantleArealHeatCapacity * coolContrastAfterLiquid);
        const double coolPlateauDuration =
            -(defaultMantleArealHeatCapacity / 30.0) * std::log1p(-coolPlateauFraction);
        const double coolContrastAfterPlateau = coolContrastAfterLiquid * (1.0 - coolPlateauFraction);
        const double coolRemainingSolidDuration =
            kCoolingCrossDurationSeconds - coolLiquidDuration - coolPlateauDuration;
        const double coolSolidStageEnergy =
            waterSolidReducedHeatCapacity * coolContrastAfterPlateau *
            (-std::expm1((-30.0 * coolRemainingSolidDuration) / waterSolidReducedHeatCapacity));
        const double analyticCoolCrossFinalTemperatureKelvin =
            273.15 - (coolSolidStageEnergy / waterSolidArealHeatCapacity);

        const double heatCrossSingleTemperatureKelvin = heatCrossSingleWorld.latestPlanetDiagnostics.meanTemperatureKelvin;
        const double heatCrossChunkedTemperatureKelvin = heatCrossChunkedWorld.latestPlanetDiagnostics.meanTemperatureKelvin;
        const double coolCrossSingleTemperatureKelvin = coolCrossSingleWorld.latestPlanetDiagnostics.meanTemperatureKelvin;
        const double coolCrossChunkedTemperatureKelvin = coolCrossChunkedWorld.latestPlanetDiagnostics.meanTemperatureKelvin;
        const bool waterCrossingsPassed =
            heatCrossSingleTemperatureKelvin > 274.0 &&
            heatCrossSingleWorld.latestPlanetDiagnostics.meanSolidFraction < 1.0e-5 &&
            heatCrossSingleWorld.currentPlanetState.cellMaterialIdentifiers[0U] == material::MaterialIdentifier::Water &&
            std::abs(heatCrossSingleTemperatureKelvin - analyticHeatCrossFinalTemperatureKelvin) < 5.0e-3 &&
            std::abs(heatCrossSingleTemperatureKelvin - heatCrossChunkedTemperatureKelvin) < 5.0e-3 &&
            std::abs(heatCrossSingleWorld.latestPlanetDiagnostics.relativeEnergyBudgetDrift) < 1.0e-10 &&
            std::abs(computeSurfaceNormalizedBudgetResidual(heatCrossSingleWorld)) < 1.0e-7 &&
            coolCrossSingleTemperatureKelvin < 272.0 &&
            coolCrossSingleWorld.latestPlanetDiagnostics.meanSolidFraction > 0.9999 &&
            coolCrossSingleWorld.currentPlanetState.cellMaterialIdentifiers[0U] == material::MaterialIdentifier::Ice &&
            coolCrossSingleWorld.latestPlanetDiagnostics.totalMantleEnergyDeltaJoules > 0.0 &&
            std::abs(coolCrossSingleTemperatureKelvin - analyticCoolCrossFinalTemperatureKelvin) < 5.0e-3 &&
            std::abs(coolCrossSingleTemperatureKelvin - coolCrossChunkedTemperatureKelvin) < 5.0e-3 &&
            std::abs(coolCrossSingleWorld.latestPlanetDiagnostics.relativeEnergyBudgetDrift) < 1.0e-10 &&
            std::abs(computeSurfaceNormalizedBudgetResidual(coolCrossSingleWorld)) < 1.0e-7;

        // 12d. Finite-width silicate melting interval (Peridotite, 1400..2000 K):
        //      (i) Inside mushy zone (1700 K, mantle 1950 K, G=30, 30h) verifying effective mush heat capacity;
        //      (ii) Full 3-regime heating crossing (1300 K -> mush -> liquid > 2000 K) and cooling crossing
        //           (2100 K -> mush -> solid < 1400 K) with two-way energy conservation and step invariance.
        const material::MaterialIdentifier moltenPeridotiteIdentifier =
            material::resolveThermodynamicMaterialIdentifier(material::MaterialIdentifier::Peridotite);
        const auto peridotiteProperties = material::getMaterialProperties(moltenPeridotiteIdentifier);
        const double peridotiteSolidHeatCapacityRatio =
            material::computeSolidSpecificHeatCapacityRatio(material::MaterialIdentifier::Peridotite);
        const double peridotiteSolidusTemperatureKelvin = peridotiteProperties.solidusTemperatureKelvin;
        const double peridotiteLiquidusTemperatureKelvin = peridotiteProperties.liquidusTemperatureKelvin;
        const double peridotiteSolidusEnthalpy =
            material::computeSolidusSpecificEnthalpyEquivalentKelvin(material::MaterialIdentifier::Peridotite);
        const double peridotiteLiquidusEnthalpy =
            material::computeLiquidusSpecificEnthalpyEquivalentKelvin(material::MaterialIdentifier::Peridotite);
        const double peridotiteVolumetricHeatCapacity =
            peridotiteProperties.referenceDensityKilogramsPerCubicMeter *
            peridotiteProperties.specificHeatCapacityJoulesPerKilogramKelvin;
        const double peridotiteMushEffectiveRatio =
            (peridotiteLiquidusEnthalpy - peridotiteSolidusEnthalpy) /
            (peridotiteLiquidusTemperatureKelvin - peridotiteSolidusTemperatureKelvin);
        const double peridotiteSolidArealHeatCapacity =
            peridotiteVolumetricHeatCapacity * peridotiteSolidHeatCapacityRatio;
        const double peridotiteMushArealHeatCapacity =
            peridotiteVolumetricHeatCapacity * peridotiteMushEffectiveRatio;
        const double peridotiteLiquidArealHeatCapacity = peridotiteVolumetricHeatCapacity;
        const double peridotiteSolidReducedHeatCapacity =
            peridotiteSolidArealHeatCapacity / (1.0 + peridotiteSolidArealHeatCapacity / defaultMantleArealHeatCapacity);
        const double peridotiteMushReducedHeatCapacity =
            peridotiteMushArealHeatCapacity / (1.0 + peridotiteMushArealHeatCapacity / defaultMantleArealHeatCapacity);
        const double peridotiteLiquidReducedHeatCapacity =
            peridotiteLiquidArealHeatCapacity / (1.0 + peridotiteLiquidArealHeatCapacity / defaultMantleArealHeatCapacity);

        // (i) Inside Peridotite mush (50% solid at 1700 K, mantle 1950 K, G=30, 30h).
        constexpr double kPeridotiteMushDurationSeconds = 30.0 * 3600.0;
        const double peridotiteHalfMushEnthalpy = 0.5 * (peridotiteSolidusEnthalpy + peridotiteLiquidusEnthalpy);
        engine::world::SimulationWorldState peridotiteMushSingleWorld = configureIsolatedGeothermalWorld(
            material::MaterialIdentifier::Peridotite, 1.0, peridotiteHalfMushEnthalpy, 1950.0, 200.0, 30.0, -1.0
        );
        engine::world::SimulationWorldState peridotiteMushChunkedWorld = configureIsolatedGeothermalWorld(
            material::MaterialIdentifier::Peridotite, 1.0, peridotiteHalfMushEnthalpy, 1950.0, 200.0, 30.0, -1.0
        );
        if (!runGeothermalJumpSteps(peridotiteMushSingleWorld, 1U, kPeridotiteMushDurationSeconds) ||
            !runGeothermalJumpSteps(peridotiteMushChunkedWorld, 16U, kPeridotiteMushDurationSeconds / 16.0)) {
            return false;
        }
        const double peridotiteMidpointTemperatureKelvin =
            0.5 * (peridotiteSolidusTemperatureKelvin + peridotiteLiquidusTemperatureKelvin);
        const double analyticPeridotiteMushEnergyJoules =
            peridotiteMushReducedHeatCapacity * (1950.0 - peridotiteMidpointTemperatureKelvin) *
            (-std::expm1((-30.0 * kPeridotiteMushDurationSeconds) / peridotiteMushReducedHeatCapacity));
        const double analyticPeridotiteMushTemperatureKelvin =
            peridotiteMidpointTemperatureKelvin + (analyticPeridotiteMushEnergyJoules / peridotiteMushArealHeatCapacity);

        // (ii) Peridotite 3-regime crossings: heating (1300 K -> >2000 K) and cooling (2100 K -> <1400 K).
        constexpr double kPeridotiteCrossDurationSeconds = 3.0 * 86400.0;
        const double peridotiteColdSolidEnthalpy =
            material::computeSpecificEnthalpyEquivalentKelvin(1300.0, material::MaterialIdentifier::Peridotite);
        const double peridotiteHotLiquidEnthalpy =
            material::computeSpecificEnthalpyEquivalentKelvin(2100.0, material::MaterialIdentifier::Peridotite);
        engine::world::SimulationWorldState peridotiteHeatSingleWorld = configureIsolatedGeothermalWorld(
            material::MaterialIdentifier::Peridotite, 1.0, peridotiteColdSolidEnthalpy, 2350.0, 200.0, 60.0, -1.0
        );
        engine::world::SimulationWorldState peridotiteHeatChunkedWorld = configureIsolatedGeothermalWorld(
            material::MaterialIdentifier::Peridotite, 1.0, peridotiteColdSolidEnthalpy, 2350.0, 200.0, 60.0, -1.0
        );
        engine::world::SimulationWorldState peridotiteCoolSingleWorld = configureIsolatedGeothermalWorld(
            material::MaterialIdentifier::Peridotite, 1.0, peridotiteHotLiquidEnthalpy, 1100.0, 200.0, 60.0, -1.0
        );
        engine::world::SimulationWorldState peridotiteCoolChunkedWorld = configureIsolatedGeothermalWorld(
            material::MaterialIdentifier::Peridotite, 1.0, peridotiteHotLiquidEnthalpy, 1100.0, 200.0, 60.0, -1.0
        );
        if (!runGeothermalJumpSteps(peridotiteHeatSingleWorld, 1U, kPeridotiteCrossDurationSeconds) ||
            !runGeothermalJumpSteps(peridotiteHeatChunkedWorld, 24U, kPeridotiteCrossDurationSeconds / 24.0) ||
            !runGeothermalJumpSteps(peridotiteCoolSingleWorld, 1U, kPeridotiteCrossDurationSeconds) ||
            !runGeothermalJumpSteps(peridotiteCoolChunkedWorld, 24U, kPeridotiteCrossDurationSeconds / 24.0)) {
            return false;
        }
        const double peridotiteTotalMushEnergy =
            (peridotiteLiquidusEnthalpy - peridotiteSolidusEnthalpy) * peridotiteVolumetricHeatCapacity;
        const double peridotiteHeatSolidEnergy =
            peridotiteSolidArealHeatCapacity * (peridotiteSolidusTemperatureKelvin - 1300.0);
        const double peridotiteHeatSolidFraction =
            peridotiteHeatSolidEnergy / (peridotiteSolidReducedHeatCapacity * (2350.0 - 1300.0));
        const double peridotiteHeatSolidDuration =
            -(peridotiteSolidReducedHeatCapacity / 60.0) * std::log1p(-peridotiteHeatSolidFraction);
        const double peridotiteHeatContrastAfterSolid = (2350.0 - 1300.0) * (1.0 - peridotiteHeatSolidFraction);
        const double peridotiteHeatMushFraction =
            peridotiteTotalMushEnergy / (peridotiteMushReducedHeatCapacity * peridotiteHeatContrastAfterSolid);
        const double peridotiteHeatMushDuration =
            -(peridotiteMushReducedHeatCapacity / 60.0) * std::log1p(-peridotiteHeatMushFraction);
        const double peridotiteHeatContrastAfterMush =
            peridotiteHeatContrastAfterSolid * (1.0 - peridotiteHeatMushFraction);
        const double peridotiteHeatLiquidDuration =
            kPeridotiteCrossDurationSeconds - peridotiteHeatSolidDuration - peridotiteHeatMushDuration;
        const double peridotiteHeatLiquidEnergy =
            peridotiteLiquidReducedHeatCapacity * peridotiteHeatContrastAfterMush *
            (-std::expm1((-60.0 * peridotiteHeatLiquidDuration) / peridotiteLiquidReducedHeatCapacity));
        const double analyticPeridotiteHeatTemperatureKelvin =
            peridotiteLiquidusTemperatureKelvin + (peridotiteHeatLiquidEnergy / peridotiteLiquidArealHeatCapacity);

        const double peridotiteCoolLiquidEnergy =
            peridotiteLiquidArealHeatCapacity * (2100.0 - peridotiteLiquidusTemperatureKelvin);
        const double peridotiteCoolLiquidFraction =
            peridotiteCoolLiquidEnergy / (peridotiteLiquidReducedHeatCapacity * (2100.0 - 1100.0));
        const double peridotiteCoolLiquidDuration =
            -(peridotiteLiquidReducedHeatCapacity / 60.0) * std::log1p(-peridotiteCoolLiquidFraction);
        const double peridotiteCoolContrastAfterLiquid = (2100.0 - 1100.0) * (1.0 - peridotiteCoolLiquidFraction);
        const double peridotiteCoolMushFraction =
            peridotiteTotalMushEnergy / (peridotiteMushReducedHeatCapacity * peridotiteCoolContrastAfterLiquid);
        const double peridotiteCoolMushDuration =
            -(peridotiteMushReducedHeatCapacity / 60.0) * std::log1p(-peridotiteCoolMushFraction);
        const double peridotiteCoolContrastAfterMush =
            peridotiteCoolContrastAfterLiquid * (1.0 - peridotiteCoolMushFraction);
        const double peridotiteCoolSolidDuration =
            kPeridotiteCrossDurationSeconds - peridotiteCoolLiquidDuration - peridotiteCoolMushDuration;
        const double peridotiteCoolSolidEnergy =
            peridotiteSolidReducedHeatCapacity * peridotiteCoolContrastAfterMush *
            (-std::expm1((-60.0 * peridotiteCoolSolidDuration) / peridotiteSolidReducedHeatCapacity));
        const double analyticPeridotiteCoolTemperatureKelvin =
            peridotiteSolidusTemperatureKelvin - (peridotiteCoolSolidEnergy / peridotiteSolidArealHeatCapacity);

        const double peridotiteMushSingleTemperatureKelvin =
            peridotiteMushSingleWorld.latestPlanetDiagnostics.meanTemperatureKelvin;
        const double peridotiteMushChunkedTemperatureKelvin =
            peridotiteMushChunkedWorld.latestPlanetDiagnostics.meanTemperatureKelvin;
        const double peridotiteHeatSingleTemperatureKelvin =
            peridotiteHeatSingleWorld.latestPlanetDiagnostics.meanTemperatureKelvin;
        const double peridotiteHeatChunkedTemperatureKelvin =
            peridotiteHeatChunkedWorld.latestPlanetDiagnostics.meanTemperatureKelvin;
        const double peridotiteCoolSingleTemperatureKelvin =
            peridotiteCoolSingleWorld.latestPlanetDiagnostics.meanTemperatureKelvin;
        const double peridotiteCoolChunkedTemperatureKelvin =
            peridotiteCoolChunkedWorld.latestPlanetDiagnostics.meanTemperatureKelvin;

        const bool peridotiteMushPassed =
            std::abs(peridotiteMushSingleTemperatureKelvin - analyticPeridotiteMushTemperatureKelvin) < 5.0e-3 &&
            std::abs(peridotiteMushSingleTemperatureKelvin - peridotiteMushChunkedTemperatureKelvin) < 5.0e-3 &&
            std::abs(peridotiteMushSingleWorld.latestPlanetDiagnostics.relativeEnergyBudgetDrift) < 1.0e-10 &&
            std::abs(computeSurfaceNormalizedBudgetResidual(peridotiteMushSingleWorld)) < 1.0e-7 &&
            peridotiteHeatSingleTemperatureKelvin > 2005.0 &&
            peridotiteHeatSingleWorld.latestPlanetDiagnostics.meanSolidFraction < 1.0e-5 &&
            std::abs(peridotiteHeatSingleTemperatureKelvin - analyticPeridotiteHeatTemperatureKelvin) < 5.0e-2 &&
            std::abs(peridotiteHeatSingleTemperatureKelvin - peridotiteHeatChunkedTemperatureKelvin) < 5.0e-2 &&
            std::abs(peridotiteHeatSingleWorld.latestPlanetDiagnostics.relativeEnergyBudgetDrift) < 1.0e-10 &&
            std::abs(computeSurfaceNormalizedBudgetResidual(peridotiteHeatSingleWorld)) < 1.0e-7 &&
            peridotiteCoolSingleTemperatureKelvin < 1395.0 &&
            peridotiteCoolSingleWorld.latestPlanetDiagnostics.meanSolidFraction > 0.9999 &&
            peridotiteCoolSingleWorld.latestPlanetDiagnostics.totalMantleEnergyDeltaJoules > 0.0 &&
            std::abs(peridotiteCoolSingleTemperatureKelvin - analyticPeridotiteCoolTemperatureKelvin) < 5.0e-2 &&
            std::abs(peridotiteCoolSingleTemperatureKelvin - peridotiteCoolChunkedTemperatureKelvin) < 5.0e-2 &&
            std::abs(peridotiteCoolSingleWorld.latestPlanetDiagnostics.relativeEnergyBudgetDrift) < 1.0e-10 &&
            std::abs(computeSurfaceNormalizedBudgetResidual(peridotiteCoolSingleWorld)) < 1.0e-7;

        const bool issue141Passed =
            waterPlateauPassed && finiteMantlePassed && waterCrossingsPassed && peridotiteMushPassed;

        std::printf(
            "[test-gpu] #141 piecewise geothermal exchange: waterPlateau(1x=%.4f 2x=%.4f 32x=%.4f surf=%.4f analytic=%.4f MJ/m^2 ice=%.3f%% exp=%.3f%% drift=%.2e) | "
            "finiteMantle(1x=%.4f 20x=%.4f exp=%.4f MJ/m^2 upper=%.4f..%.4f K mean=%.4f K exp=%.4f K) | "
            "waterCross(heat=%.4f/%.4f exp=%.4fK | cool=%.4f/%.4f exp=%.4fK) | "
            "peridotite(mush=%.4f/%.4f exp=%.4fK | heat=%.3f/%.3f exp=%.3fK | cool=%.3f/%.3f exp=%.3fK)\n",
            waterSingleMegajoules,
            waterTwoHalfMegajoules,
            waterThirtyTwoMegajoules,
            surfaceCenterTransferredMegajoulesPerSquareMeter,
            analyticWaterExchangeMegajoulesPerSquareMeter,
            waterSingleIceFraction * 100.0,
            analyticWaterRemainingIceFraction * 100.0,
            waterSingleBudgetDrift,
            finiteMantleSingleMegajoules,
            finiteMantleChunkedMegajoules,
            analyticFiniteMantleExchangeJoules * 1.0e-6,
            finiteMantleDiagnostics.minimumUpperMantleTemperatureKelvin,
            finiteMantleDiagnostics.maximumUpperMantleTemperatureKelvin,
            finiteMantleDiagnostics.meanWholeMantleTemperatureKelvin,
            analyticFiniteMantleTemperatureKelvin,
            heatCrossSingleTemperatureKelvin,
            heatCrossChunkedTemperatureKelvin,
            analyticHeatCrossFinalTemperatureKelvin,
            coolCrossSingleTemperatureKelvin,
            coolCrossChunkedTemperatureKelvin,
            analyticCoolCrossFinalTemperatureKelvin,
            peridotiteMushSingleTemperatureKelvin,
            peridotiteMushChunkedTemperatureKelvin,
            analyticPeridotiteMushTemperatureKelvin,
            peridotiteHeatSingleTemperatureKelvin,
            peridotiteHeatChunkedTemperatureKelvin,
            analyticPeridotiteHeatTemperatureKelvin,
            peridotiteCoolSingleTemperatureKelvin,
            peridotiteCoolChunkedTemperatureKelvin,
            analyticPeridotiteCoolTemperatureKelvin
        );
        if (!issue141Passed) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#141 piecewise geothermal exchange: plateau=%s finiteMantle=%s waterCross=%s peridotite=%s)\n",
                waterPlateauPassed ? "PASS" : "FAIL",
                finiteMantlePassed ? "PASS" : "FAIL",
                waterCrossingsPassed ? "PASS" : "FAIL",
                peridotiteMushPassed ? "PASS" : "FAIL"
            );
            return false;
        }
    }

    return true;
}

} // namespace derivean::application::test
