#include "clock/radiation/RadiationClockChecks.hpp"

#include "device/service/GraphicsDevice.hpp"
#include "gpu/type/GpuSurfaceCellState.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"
#include "surface/fixture/SurfaceCellIndex.hpp"
#include "world/type/SimulationWorldState.hpp"


#include "material/fn/BlackbodyRadiation.hpp"
#include "material/fn/MaterialCatalog.hpp"
#include "material/fn/PhaseEquilibrium.hpp"
#include "planet/fn/InitializePlanetState.hpp"
#include "math/type/Vector3Double.hpp"
#include "time/fn/SimulationClockOperations.hpp"
#include "voxel/fn/SurfaceAnchorFunctions.hpp"
#include "world/lifecycle/fn/SimulationWorldLifecycle.hpp"
#include "world/time/fn/WorldSimulationClock.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <numbers>
#include <vector>

namespace derivean::application::test::clock::radiation {

bool verifyNoDeferredSurfaceRadiationShift84(const render::device::GraphicsDevice& graphicsDevice) {
    using namespace derivean::simulation;
    auto buildSiteWorld = []() {
        engine::world::SimulationWorldState w = engine::world::createInitialSimulationWorld(42ULL);
        w.planetConfiguration.primaryFluidMaterial = material::MaterialIdentifier::Water;
        w.planetConfiguration.referenceFluidDepthMeters = 4.0;
        w.planetConfiguration.initialMeanTemperatureKelvin = 278.0;
        w.planetConfiguration.initialTemperatureAnomalyKelvin = 0.0;
        w.planetConfiguration.initialWaveAmplitudeMeters = 0.0;
        w.planetConfiguration.astronomyConfiguration.axialObliquityRadians = 0.0;
        w.initialPlanetState = planet::initializePlanetState(w.planetGrid, w.planetConfiguration);
        w.currentPlanetState = w.initialPlanetState;
        w.surfaceAnchor = engine::voxel::buildSurfaceAnchorAtDirection(w.planetGrid, math::Vector3Double{1.0, 0.0, 0.0});
        return w;
    };

    // Exact #84 reproduction: 124 frames (1.984 s) + jump 1d + 1 frame (0.016 s) vs 125 frames (2.0 s) + jump 1d.
    // Both reach t = 86,402 s and must agree in net radiative exchange (zero shifted daytime heating).
    engine::world::SimulationWorldState controlWorld = buildSiteWorld();
    engine::world::SimulationWorldState splitWorld = buildSiteWorld();
    render::simulation::GpuSimulationEngine controlEngine, splitEngine;
    if (!controlEngine.initialize(graphicsDevice, controlWorld) ||
        !splitEngine.initialize(graphicsDevice, splitWorld)) {
        controlEngine.shutdown();
        splitEngine.shutdown();
        return false;
    }

    auto runFrames = [&](render::simulation::GpuSimulationEngine& eng, engine::world::SimulationWorldState& w, int count) {
        SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        for (int i = 0; i < count; ++i) {
            const double dt = engine::world::consumeFrameSimulationDeltaSeconds(w, 0.016);
            eng.dispatchFrameSimulation(cmd, w, dt, glm::vec3{0.0f, 2.0f, 0.0f}, glm::vec3{0.0f, -1.0f, 0.0f}, false);
        }
        SDL_SubmitGPUCommandBuffer(cmd);
        SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
    };

    runFrames(controlEngine, controlWorld, 125);
    controlWorld.isSimulationPaused = true;
    {
        SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        controlWorld.pendingRadiativeTimeJumpSeconds = 86400.0;
        controlEngine.dispatchFrameSimulation(cmd, controlWorld, 0.0, glm::vec3{0.0f, 2.0f, 0.0f}, glm::vec3{0.0f, -1.0f, 0.0f}, false);
        SDL_SubmitGPUCommandBuffer(cmd);
        SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
    }

    runFrames(splitEngine, splitWorld, 124);
    splitWorld.isSimulationPaused = true;
    {
        SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        splitWorld.pendingRadiativeTimeJumpSeconds = 86400.0;
        splitEngine.dispatchFrameSimulation(cmd, splitWorld, 0.0, glm::vec3{0.0f, 2.0f, 0.0f}, glm::vec3{0.0f, -1.0f, 0.0f}, false);
        SDL_SubmitGPUCommandBuffer(cmd);
        SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
    }
    splitWorld.isSimulationPaused = false;
    runFrames(splitEngine, splitWorld, 1);

    std::vector<engine::gpu::GpuSurfaceCellState> ctrlStates, splitStates;
    const bool ok =
        controlEngine.downloadActiveSurfaceStates(ctrlStates) &&
        splitEngine.downloadActiveSurfaceStates(splitStates);
    controlEngine.shutdown();
    splitEngine.shutdown();
    if (!ok) {
        return false;
    }

    const auto& cCell = ctrlStates[flatSurfaceIndex(0U, 256U, 256U)];
    const auto& sCell = splitStates[flatSurfaceIndex(0U, 256U, 256U)];
    const double ctrlRad =
        static_cast<double>(cCell.cumulativeRadiatedDepthTemperature) + static_cast<double>(cCell.cumulativeRadiatedDepthTemperatureLow);
    const double splitRad =
        static_cast<double>(sCell.cumulativeRadiatedDepthTemperature) + static_cast<double>(sCell.cumulativeRadiatedDepthTemperatureLow);
    if (std::abs(ctrlRad - splitRad) > 0.02) {
        std::fprintf(
            stderr,
            "[test-gpu] FAILED (#84 pre-jump pending radiation): ctrlRad=%.6f splitRad=%.6f\n",
            ctrlRad, splitRad
        );
        return false;
    }
    return true;
}

} // namespace derivean::application::test::clock::radiation
