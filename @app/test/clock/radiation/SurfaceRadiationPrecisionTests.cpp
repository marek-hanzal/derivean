// A single controlled radiative exchange ledger compares accumulated live and deep-time energy at double-single precision (342 lines).
#include "clock/radiation/RadiationClockChecks.hpp"

#include "device/service/GraphicsDevice.hpp"
#include "gpu/constant/GpuSurfaceDomainConstants.hpp"
#include "gpu/type/GpuSurfaceCellState.hpp"
#include "surface/ledger/fn/ReadSurfaceDomainLedger.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"
#include "surface/fixture/SurfaceCellIndex.hpp"
#include "surface/transport/SurfaceBudgetMeasurements.hpp"
#include "world/type/SimulationWorldState.hpp"


#include "material/fn/BlackbodyRadiation.hpp"
#include "material/fn/MaterialCatalog.hpp"
#include "material/fn/PhaseEquilibrium.hpp"
#include "planet/fn/InitializePlanetState.hpp"
#include "planet/inspection/fn/SampleContinuousPlanet.hpp"
#include "time/fn/SimulationClockOperations.hpp"
#include "voxel/fn/SurfaceAnchorFunctions.hpp"
#include "world/lifecycle/fn/SimulationWorldLifecycle.hpp"
#include "world/transition/fn/MoveSurfaceCameraAndReanchor.hpp"
#include "world/time/fn/WorldSimulationClock.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <numbers>
#include <vector>

namespace derivean::application::test::clock::radiation {

bool verifyDoubleSingleSurfaceRadiationPrecision86(const render::device::GraphicsDevice& graphicsDevice) {
    using namespace derivean::simulation;
    const double testTemps[2] = {1200.0, 2250.0};

    for (double startTemp : testTemps) {
        engine::world::SimulationWorldState world = engine::world::createInitialSimulationWorld(42ULL);
        world.planetConfiguration.referenceFluidDepthMeters = 2000.0;
        world.planetConfiguration.initialMeanTemperatureKelvin = startTemp;
        world.planetConfiguration.initialTemperatureAnomalyKelvin = 0.0;
        world.planetConfiguration.initialWaveAmplitudeMeters = 0.0;
        world.planetConfiguration.astronomyConfiguration.enableSolarInsolation = false;
        world.planetConfiguration.interiorConfiguration.enableInteriorGeothermalHeat = false;
        world.planetConfiguration.interiorConfiguration.enableRadiogenicDecay = false;
        world.initialPlanetState = planet::initializePlanetState(world.planetGrid, world.planetConfiguration);
        world.currentPlanetState = world.initialPlanetState;

        const auto props = material::getMaterialProperties(world.planetConfiguration.primaryFluidMaterial);
        const double initialTheta =
            material::computeSpecificEnthalpyEquivalentKelvin(startTemp, world.planetConfiguration.primaryFluidMaterial);
        const auto initialEquilibrium =
            material::equilibratePhaseFromEnthalpy(initialTheta, world.planetConfiguration.primaryFluidMaterial);
        const auto opticalProperties = material::getMaterialProperties(initialEquilibrium.effectiveMaterialIdentifier);
        const double analyticFluxWattsPerSquareMeter =
            material::computeRadiativeHeatFluxWattsPerSquareMeter(opticalProperties.thermalEmissivity, startTemp, 2.7255);
        const double fp64ExpectedDeltaTheta =
            (analyticFluxWattsPerSquareMeter * 12.0) /
            (props.referenceDensityKilogramsPerCubicMeter *
             props.specificHeatCapacityJoulesPerKilogramKelvin *
             2000.0);

        render::simulation::GpuSimulationEngine engine;
        if (!engine.initialize(graphicsDevice, world)) {
            return false;
        }
        std::vector<engine::gpu::GpuSurfaceCellState> initialStates;
        if (!engine.downloadActiveSurfaceStates(initialStates)) {
            engine.shutdown();
            return false;
        }
        const auto initialComposite = integrateCompositeNonOverlappingBudget(initialStates);

        for (int batch = 0; batch < 10; ++batch) {
            SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            for (int f = 0; f < 60; ++f) {
                const double dt = engine::world::consumeFrameSimulationDeltaSeconds(world, 0.020);
                engine.dispatchFrameSimulation(cmd, world, dt, glm::vec3{0.0f, 2.0f, 0.0f}, glm::vec3{0.0f, -1.0f, 0.0f}, false);
            }
            SDL_SubmitGPUCommandBuffer(cmd);
        }
        SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());

        std::vector<engine::gpu::GpuSurfaceCellState> finalStates;
        std::array<render::simulation::SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount> finalLedger{};
        const bool downloaded =
            engine.downloadActiveSurfaceStates(finalStates) &&
            engine.downloadSurfaceBoundaryLedger(finalLedger);
        engine.shutdown();
        if (!downloaded) {
            return false;
        }
        const auto initialBudgets = integrateSurfaceBudgets(initialStates);
        const auto finalBudgets = integrateSurfaceBudgets(finalStates);
        const auto finalComposite = integrateCompositeNonOverlappingBudget(finalStates);

        if (!verifyLedgerMatchesIntegratedChange("#86 600x20ms live surface radiation", initialBudgets, finalBudgets, finalLedger)) {
            return false;
        }

        // 1. On locked solid crust (zero wave volume oscillation across AMR boundaries), every domain's
        //    live enthalpy drop and radiated ledger must match FP64 to < 0.2% (#86).
        if (startTemp < 1300.0) {
            for (std::uint32_t d = 0U; d < engine::gpu::gpuSurfaceDomainCount; ++d) {
                const double domainRadiatedDeltaTheta =
                    finalBudgets.radiatedEnthalpyKelvinCubicMeters[d] / std::max(finalBudgets.volumeCubicMeters[d], 1.0e-3);
                const double radRelErr =
                    std::abs(domainRadiatedDeltaTheta - fp64ExpectedDeltaTheta) / std::max(fp64ExpectedDeltaTheta, 1.0e-12);
                const double domainFinalTheta =
                    finalBudgets.enthalpyKelvinCubicMeters[d] / std::max(finalBudgets.volumeCubicMeters[d], 1.0e-3);
                const double domainEnthalpyDeltaTheta = initialTheta - domainFinalTheta;
                const double enthalpyRelErr =
                    std::abs(domainEnthalpyDeltaTheta - fp64ExpectedDeltaTheta) / std::max(fp64ExpectedDeltaTheta, 1.0e-12);
                if (radRelErr > 0.002 || enthalpyRelErr > 0.002) {
                    std::fprintf(
                        stderr,
                        "[test-gpu] FAILED (#86 T=%.0f K domain %u solid live): thetaDrop=%.9f radDrop=%.9f fp64=%.9f\n",
                        startTemp, d, domainEnthalpyDeltaTheta, domainRadiatedDeltaTheta, fp64ExpectedDeltaTheta
                    );
                    return false;
                }
            }
        }

        // 2. Non-overlapping composite radiated energy / composite volume and total energy closure (#86).
        const double compositeRadiatedDeltaTheta =
            finalComposite.radiatedEnthalpyKelvinCubicMeters / std::max(finalComposite.volumeCubicMeters, 1.0e-3);
        const double compositeRelErr =
            std::abs(compositeRadiatedDeltaTheta - fp64ExpectedDeltaTheta) / std::max(fp64ExpectedDeltaTheta, 1.0e-12);
        const double compositeClosureRelErr =
            std::abs(initialComposite.enthalpyKelvinCubicMeters -
                     finalComposite.enthalpyKelvinCubicMeters -
                     finalComposite.radiatedEnthalpyKelvinCubicMeters) /
            std::max(std::abs(initialComposite.enthalpyKelvinCubicMeters), 1.0);
        if (compositeRelErr > 0.002 || compositeClosureRelErr > 1.0e-5) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#86 T=%.0f K composite): radDeltaTheta=%.9f fp64=%.9f relErr=%.5f closureErr=%.3e\n",
                startTemp, compositeRadiatedDeltaTheta, fp64ExpectedDeltaTheta, compositeRelErr, compositeClosureRelErr
            );
            return false;
        }

        // 3. Direct 600 x 20 ms pure radiative accumulation on stationary molten/solid columns (zero wave depth noise):
        //    proves 48-bit double-single enthalpy + radiated precision matches FP64 to < 0.1% across all 4 domains (#86).
        engine::world::SimulationWorldState pureRadWorld = engine::world::createInitialSimulationWorld(42ULL);
        pureRadWorld.planetConfiguration.referenceFluidDepthMeters = 2000.0;
        pureRadWorld.planetConfiguration.initialMeanTemperatureKelvin = startTemp;
        pureRadWorld.planetConfiguration.initialTemperatureAnomalyKelvin = 0.0;
        pureRadWorld.planetConfiguration.initialWaveAmplitudeMeters = 0.0;
        pureRadWorld.planetConfiguration.astronomyConfiguration.enableSolarInsolation = false;
        pureRadWorld.planetConfiguration.interiorConfiguration.enableInteriorGeothermalHeat = false;
        pureRadWorld.planetConfiguration.interiorConfiguration.enableRadiogenicDecay = false;
        pureRadWorld.initialPlanetState = planet::initializePlanetState(pureRadWorld.planetGrid, pureRadWorld.planetConfiguration);
        pureRadWorld.currentPlanetState = pureRadWorld.initialPlanetState;
        pureRadWorld.isSimulationPaused = true;

        render::simulation::GpuSimulationEngine pureRadEngine;
        if (!pureRadEngine.initialize(graphicsDevice, pureRadWorld)) {
            return false;
        }
        for (int batch = 0; batch < 10; ++batch) {
            SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            for (int f = 0; f < 60; ++f) {
                pureRadEngine.dispatchRadiativeTimeJump(cmd, pureRadWorld, 0.020);
            }
            SDL_SubmitGPUCommandBuffer(cmd);
        }
        SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
        std::vector<engine::gpu::GpuSurfaceCellState> pureRadStates;
        const bool downloadedPure = pureRadEngine.downloadActiveSurfaceStates(pureRadStates);
        pureRadEngine.shutdown();
        if (!downloadedPure) {
            return false;
        }
        const auto pureBudgets = integrateSurfaceBudgets(pureRadStates);
        for (std::uint32_t d = 0U; d < engine::gpu::gpuSurfaceDomainCount; ++d) {
            const double pureThetaDrop =
                initialTheta - (pureBudgets.enthalpyKelvinCubicMeters[d] / std::max(pureBudgets.volumeCubicMeters[d], 1.0e-3));
            const double pureRadDrop =
                pureBudgets.radiatedEnthalpyKelvinCubicMeters[d] / std::max(pureBudgets.volumeCubicMeters[d], 1.0e-3);
            const double thetaErr = std::abs(pureThetaDrop - fp64ExpectedDeltaTheta) / std::max(fp64ExpectedDeltaTheta, 1.0e-12);
            const double radErr = std::abs(pureRadDrop - fp64ExpectedDeltaTheta) / std::max(fp64ExpectedDeltaTheta, 1.0e-12);
            if (thetaErr > 0.001 || radErr > 0.001) {
                std::fprintf(
                    stderr,
                    "[test-gpu] FAILED (#86 T=%.0f K domain %u pure 600x20ms): thetaDrop=%.9f radDrop=%.9f fp64=%.9f\n",
                    startTemp, d, pureThetaDrop, pureRadDrop, fp64ExpectedDeltaTheta
                );
                return false;
            }
        }
    }

    // 4. Paused walking reanchor parent-to-child 48-bit enthalpy inheritance (#86 review):
    //    After a 2 s radiative jump on uniform 1200 K solid Peridotite and a paused 4 m east reanchor,
    //    newly exposed D0 cell (511, 256) must retain nonzero low enthalpy and match parent D1 and
    //    retained D0 cell (479, 256) to < 1e-6 K.
    {
        engine::world::SimulationWorldState shiftWorld = engine::world::createInitialSimulationWorld(42ULL);
        shiftWorld.planetConfiguration.referenceFluidDepthMeters = 2000.0;
        shiftWorld.planetConfiguration.initialMeanTemperatureKelvin = 1200.0;
        shiftWorld.planetConfiguration.initialTemperatureAnomalyKelvin = 0.0;
        shiftWorld.planetConfiguration.initialWaveAmplitudeMeters = 0.0;
        shiftWorld.planetConfiguration.astronomyConfiguration.enableSolarInsolation = false;
        shiftWorld.planetConfiguration.interiorConfiguration.enableInteriorGeothermalHeat = false;
        shiftWorld.planetConfiguration.interiorConfiguration.enableRadiogenicDecay = false;
        shiftWorld.initialPlanetState = planet::initializePlanetState(shiftWorld.planetGrid, shiftWorld.planetConfiguration);
        shiftWorld.currentPlanetState = shiftWorld.initialPlanetState;
        shiftWorld.isSimulationPaused = true;

        render::simulation::GpuSimulationEngine shiftEngine;
        if (!shiftEngine.initialize(graphicsDevice, shiftWorld)) {
            return false;
        }
        {
            SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            shiftEngine.dispatchRadiativeTimeJump(cmd, shiftWorld, 2.0);
            SDL_SubmitGPUCommandBuffer(cmd);
            SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
        }
        std::vector<engine::gpu::GpuSurfaceCellState> beforeStates;
        if (!shiftEngine.downloadActiveSurfaceStates(beforeStates)) {
            shiftEngine.shutdown();
            return false;
        }
        const auto& parentD1Before = beforeStates[flatSurfaceIndex(1U, 288U, 256U)];
        const double parentTheta =
            (static_cast<double>(parentD1Before.depthTemperatureProduct) +
             static_cast<double>(parentD1Before.depthTemperatureProductLow)) /
            std::max(static_cast<double>(parentD1Before.fluidDepthMeters), 1.0e-3);

        engine::world::moveSurfaceCameraAndReanchor(shiftWorld, 4.0f, 0.0f, 0.0f);
        {
            SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            shiftEngine.dispatchFrameSimulation(cmd, shiftWorld, 0.0, glm::vec3{0.0f, 2.0f, 0.0f}, glm::vec3{0.0f, -1.0f, 0.0f}, false);
            SDL_SubmitGPUCommandBuffer(cmd);
            SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
        }
        std::vector<engine::gpu::GpuSurfaceCellState> afterStates;
        const bool ok = shiftEngine.downloadActiveSurfaceStates(afterStates);
        shiftEngine.shutdown();
        if (!ok) {
            return false;
        }
        const auto& retainedD0 = afterStates[flatSurfaceIndex(0U, 479U, 256U)];
        const auto& exposedD0 = afterStates[flatSurfaceIndex(0U, 511U, 256U)];
        const double retainedTheta =
            (static_cast<double>(retainedD0.depthTemperatureProduct) +
             static_cast<double>(retainedD0.depthTemperatureProductLow)) /
            std::max(static_cast<double>(retainedD0.fluidDepthMeters), 1.0e-3);
        const double exposedTheta =
            (static_cast<double>(exposedD0.depthTemperatureProduct) +
             static_cast<double>(exposedD0.depthTemperatureProductLow)) /
            std::max(static_cast<double>(exposedD0.fluidDepthMeters), 1.0e-3);
        if (std::abs(exposedTheta - parentTheta) > 1.0e-6 ||
            std::abs(exposedTheta - retainedTheta) > 1.0e-6 ||
            exposedD0.depthTemperatureProductLow == 0.0f) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#86 paused shift 48-bit inheritance): parent=%.12f retained=%.12f exposed=%.12f exposedLo=%.9e\n",
                parentTheta, retainedTheta, exposedTheta, exposedD0.depthTemperatureProductLow
            );
            return false;
        }
    }

    // 5. Paused walking reanchor exposing Domain 3 outer edge from planet fallback (#86 review):
    //    After 7 x 4 m east walks + 2 s radiative jump + 1 more 4 m east walk on uniform 1200 K solid
    //    Peridotite, newly exposed D3 (511, 256) must retain nonzero low enthalpy and match retained
    //    D3 (510, 256) and synced planet to < 1e-6 K.
    {
        engine::world::SimulationWorldState d3World = engine::world::createInitialSimulationWorld(42ULL);
        d3World.planetConfiguration.referenceFluidDepthMeters = 2000.0;
        d3World.planetConfiguration.initialMeanTemperatureKelvin = 1200.0;
        d3World.planetConfiguration.initialTemperatureAnomalyKelvin = 0.0;
        d3World.planetConfiguration.initialWaveAmplitudeMeters = 0.0;
        d3World.planetConfiguration.astronomyConfiguration.enableSolarInsolation = false;
        d3World.planetConfiguration.interiorConfiguration.enableInteriorGeothermalHeat = false;
        d3World.initialPlanetState = planet::initializePlanetState(d3World.planetGrid, d3World.planetConfiguration);
        d3World.currentPlanetState = d3World.initialPlanetState;
        d3World.isSimulationPaused = true;

        render::simulation::GpuSimulationEngine d3Engine;
        if (!d3Engine.initialize(graphicsDevice, d3World)) {
            return false;
        }
        for (int step = 0; step < 7; ++step) {
            engine::world::moveSurfaceCameraAndReanchor(d3World, 4.0f, 0.0f, 0.0f);
            SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            d3Engine.dispatchFrameSimulation(cmd, d3World, 0.0, glm::vec3{0.0f, 2.0f, 0.0f}, glm::vec3{0.0f, -1.0f, 0.0f}, false);
            SDL_SubmitGPUCommandBuffer(cmd);
        }
        {
            SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            d3Engine.dispatchRadiativeTimeJump(cmd, d3World, 2.0);
            SDL_SubmitGPUCommandBuffer(cmd);
            SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
        }
        engine::world::moveSurfaceCameraAndReanchor(d3World, 4.0f, 0.0f, 0.0f);
        {
            SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            d3Engine.dispatchFrameSimulation(cmd, d3World, 0.0, glm::vec3{0.0f, 2.0f, 0.0f}, glm::vec3{0.0f, -1.0f, 0.0f}, false);
            SDL_SubmitGPUCommandBuffer(cmd);
            SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
        }
        std::vector<engine::gpu::GpuSurfaceCellState> d3States;
        const bool ok = d3Engine.downloadActiveSurfaceStates(d3States);
        d3Engine.shutdown();
        if (!ok) {
            return false;
        }
        const auto planetSample = planet::samplePlanetContinuousAtDirection(
            d3World.planetGrid, d3World.planetConfiguration, d3World.currentPlanetState, d3World.surfaceAnchor.anchorDirection
        );
        const auto& retainedD3 = d3States[flatSurfaceIndex(3U, 510U, 256U)];
        const auto& exposedD3 = d3States[flatSurfaceIndex(3U, 511U, 256U)];
        const double retainedTheta =
            (static_cast<double>(retainedD3.depthTemperatureProduct) +
             static_cast<double>(retainedD3.depthTemperatureProductLow)) /
            std::max(static_cast<double>(retainedD3.fluidDepthMeters), 1.0e-3);
        const double exposedTheta =
            (static_cast<double>(exposedD3.depthTemperatureProduct) +
             static_cast<double>(exposedD3.depthTemperatureProductLow)) /
            std::max(static_cast<double>(exposedD3.fluidDepthMeters), 1.0e-3);
        if (std::abs(exposedTheta - planetSample.specificEnthalpyEquivalentKelvin) > 1.0e-6 ||
            std::abs(exposedTheta - retainedTheta) > 1.0e-6 ||
            exposedD3.depthTemperatureProductLow == 0.0f) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#86 D3 fallback 48-bit inheritance): planet=%.12f retained=%.12f exposed=%.12f exposedLo=%.9e\n",
                planetSample.specificEnthalpyEquivalentKelvin, retainedTheta, exposedTheta, exposedD3.depthTemperatureProductLow
            );
            return false;
        }
    }
    return true;
}

} // namespace derivean::application::test::clock::radiation
