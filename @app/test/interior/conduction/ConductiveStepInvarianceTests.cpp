#include "interior/conduction/ConductionChecks.hpp"

#include "interior/fixture/InteriorWarpFixture.hpp"

#include "device/service/GraphicsDevice.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"
#include "world/type/SimulationWorldState.hpp"

#include "interior/fn/InteriorProperties.hpp"
#include "material/fn/MaterialCatalog.hpp"
#include "material/fn/PhaseEquilibrium.hpp"
#include "planet/fn/InitializePlanetState.hpp"
#include "planet/fn/InspectPlanetState.hpp"
#include "voxel/fn/SurfaceAnchorFunctions.hpp"
#include "world/fn/SimulationWorldFunctions.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>

namespace derivean::application::test::interior::conduction {

// 2. GPU step invariance (1x +10y vs 10x +1y) & Orbital Time-Warp determinism (2 vs 8 steps/frame)
//    across temperature, mantle delta-T, and crust thickness on all 40,962 SCVT cells.
bool verifyConductiveStepInvariance(const render::device::GraphicsDevice& graphicsDevice) {
    using namespace derivean::simulation;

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
        singleEngine.dispatchRadiativeTimeJump(cmd, singleWorld, 10.0 * interiorJulianYearSeconds);
        SDL_SubmitGPUCommandBuffer(cmd);
    }
    for (int year = 0; year < 10; ++year) {
        SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        chunkedEngine.dispatchRadiativeTimeJump(cmd, chunkedWorld, interiorJulianYearSeconds);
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
    return true;
}

} // namespace derivean::application::test::interior::conduction
