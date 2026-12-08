#include "surface/seams/SurfaceSeamChecks.hpp"

#include "device/service/GraphicsDevice.hpp"
#include "gpu/type/GpuSurfaceCellState.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"
#include "surface/fixture/SurfaceCellIndex.hpp"
#include "world/type/SimulationWorldState.hpp"

#include "gpu/constant/GpuSurfaceDomainConstants.hpp"
#include "gpu/fn/BuildGpuInitialBuffers.hpp"
#include "gpu/fn/BuildSurfaceCrustReliefParams.hpp"
#include "material/fn/MaterialCatalog.hpp"
#include "material/fn/PhaseEquilibrium.hpp"
#include "material/type/MaterialIdentifier.hpp"
#include "planet/fn/InitializePlanetState.hpp"
#include "planet/fn/InspectPlanetState.hpp"
#include "simulation/fn/CommittedSimulationEventLedger.hpp"
#include "simulation/fn/GpuResourceFactory.hpp"
#include "simulation/fn/GpuTransferOperations.hpp"
#include "simulation/fn/PlanetComputeDispatch.hpp"
#include "simulation/fn/SurfaceComputeDispatch.hpp"
#include "simulation/fn/SurfaceRadiativeCoolingDispatch.hpp"
#include "simulation/fn/SurfaceRegionPersistence.hpp"
#include "simulation/fn/SurfaceRegionReplay.hpp"
#include "time/fn/SimulationClockOperations.hpp"
#include "world/fn/SimulationWorldFunctions.hpp"

#include <SDL3/SDL_gpu.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <glm/gtc/matrix_transform.hpp>
#include <initializer_list>
#include <vector>

namespace derivean::application::test::surface::seams {

bool verifySilicateMagmaIdentityPreserved89(const render::device::GraphicsDevice& graphicsDevice) {
    using namespace derivean::simulation;

    auto runMaterialSequence = [&](material::MaterialIdentifier primaryMaterial, const char* label) -> bool {
        engine::world::SimulationWorldState world = engine::world::createInitialSimulationWorld(42ULL);
        world.planetConfiguration.primaryFluidMaterial = primaryMaterial;
        world.planetConfiguration.referenceFluidDepthMeters = 2000.0;
        world.planetConfiguration.initialMeanTemperatureKelvin = 1545.0;
        world.planetConfiguration.initialTemperatureAnomalyKelvin = 0.0;
        world.planetConfiguration.initialWaveAmplitudeMeters = 0.0;
        world.planetConfiguration.astronomyConfiguration.enableSolarInsolation = false;
        world.initialPlanetState = planet::initializePlanetState(world.planetGrid, world.planetConfiguration);
        world.currentPlanetState = world.initialPlanetState;
        world.isSimulationPaused = true;

        // Second GPU world verifying direct 1 x 11d semigroup invariance against 10d + 1d on GPU.
        engine::world::SimulationWorldState single11dWorld = engine::world::createInitialSimulationWorld(42ULL);
        single11dWorld.planetConfiguration = world.planetConfiguration;
        single11dWorld.initialPlanetState = world.initialPlanetState;
        single11dWorld.currentPlanetState = world.initialPlanetState;
        single11dWorld.isSimulationPaused = true;

        render::simulation::GpuSimulationEngine engine;
        if (!engine.initialize(graphicsDevice, world)) {
            return false;
        }

        auto applyJump = [&](double days) {
            SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            world.pendingRadiativeTimeJumpSeconds = days * 86400.0;
            engine.dispatchFrameSimulation(
                cmd, world, 0.0, glm::vec3{0.0f, 2.0f, 0.0f}, glm::vec3{0.0f, -1.0f, 0.0f}, false
            );
            SDL_SubmitGPUCommandBuffer(cmd);
            SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
        };

        applyJump(10.0);
        if (!engine.syncCurrentPlanetStateBlocking(world)) {
            engine.shutdown();
            return false;
        }
        const double planetTempAfter10d = world.currentPlanetState.temperatureKelvin[0];
        const double planetSolidAfter10d = world.currentPlanetState.solidFraction[0];

        std::vector<engine::gpu::GpuSurfaceCellState> surfaceAfter10d;
        if (!engine.downloadActiveSurfaceStates(surfaceAfter10d)) {
            engine.shutdown();
            return false;
        }
        const auto& surfaceCell10d = surfaceAfter10d[flatSurfaceIndex(0U, 256U, 256U)];

        applyJump(1.0);
        if (!engine.syncCurrentPlanetStateBlocking(world)) {
            engine.shutdown();
            return false;
        }
        std::vector<engine::gpu::GpuSurfaceCellState> surfaceAfter11d;
        const bool downloaded11d = engine.downloadActiveSurfaceStates(surfaceAfter11d);
        engine.shutdown();
        if (!downloaded11d) {
            return false;
        }

        render::simulation::GpuSimulationEngine singleEngine;
        if (!singleEngine.initialize(graphicsDevice, single11dWorld)) {
            return false;
        }
        {
            SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            single11dWorld.pendingRadiativeTimeJumpSeconds = 11.0 * 86400.0;
            singleEngine.dispatchFrameSimulation(
                cmd, single11dWorld, 0.0, glm::vec3{0.0f, 2.0f, 0.0f}, glm::vec3{0.0f, -1.0f, 0.0f}, false
            );
            SDL_SubmitGPUCommandBuffer(cmd);
            SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
        }
        const bool syncedSingle11d = singleEngine.syncCurrentPlanetStateBlocking(single11dWorld);
        singleEngine.shutdown();
        if (!syncedSingle11d) {
            return false;
        }

        const double planetTempAfter11d = world.currentPlanetState.temperatureKelvin[0];
        const double planetSolidAfter11d = world.currentPlanetState.solidFraction[0];
        const double singleTempAfter11d = single11dWorld.currentPlanetState.temperatureKelvin[0];
        const double singleSolidAfter11d = single11dWorld.currentPlanetState.solidFraction[0];
        const auto& surfaceCell11d = surfaceAfter11d[flatSurfaceIndex(0U, 256U, 256U)];

        const bool monotonePlanet =
            planetTempAfter11d <= planetTempAfter10d + 1.0e-4 &&
            planetSolidAfter11d >= planetSolidAfter10d - 1.0e-5;
        const bool monotoneSurface =
            surfaceCell11d.temperatureKelvin <= surfaceCell10d.temperatureKelvin + 1.0e-3f &&
            surfaceCell11d.solidFraction >= surfaceCell10d.solidFraction - 1.0e-4f;
        const bool semigroupConsistentPlanet =
            std::abs(planetTempAfter11d - singleTempAfter11d) < 0.05 &&
            std::abs(planetSolidAfter11d - singleSolidAfter11d) < 1.0e-3;
        const bool surfaceMatchesPlanet =
            std::abs(static_cast<double>(surfaceCell11d.temperatureKelvin) - planetTempAfter11d) < 0.05 &&
            std::abs(static_cast<double>(surfaceCell11d.solidFraction) - planetSolidAfter11d) < 1.0e-3;
        const bool energyConserved =
            std::abs(world.latestPlanetDiagnostics.relativeEnergyBudgetDrift) < 1.0e-6;

        if (!monotonePlanet || !monotoneSurface || !semigroupConsistentPlanet || !surfaceMatchesPlanet || !energyConserved) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#89 %s): planet(10d->11d) T=%.3f->%.3f solid=%.4f->%.4f | surface T=%.3f->%.3f solid=%.4f->%.4f | gpu1x11d T=%.3f solid=%.4f drift=%+.2e\n",
                label,
                planetTempAfter10d, planetTempAfter11d, planetSolidAfter10d, planetSolidAfter11d,
                surfaceCell10d.temperatureKelvin, surfaceCell11d.temperatureKelvin,
                surfaceCell10d.solidFraction, surfaceCell11d.solidFraction,
                singleTempAfter11d, singleSolidAfter11d,
                world.latestPlanetDiagnostics.relativeEnergyBudgetDrift
            );
            return false;
        }
        return true;
    };

    return runMaterialSequence(material::MaterialIdentifier::SilicateMagma, "SilicateMagma") &&
           runMaterialSequence(material::makeMoltenMaterial(material::MaterialIdentifier::Basalt), "MoltenBasalt");
}

} // namespace derivean::application::test::surface::seams
