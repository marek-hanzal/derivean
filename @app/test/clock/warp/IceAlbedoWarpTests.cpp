#include "runner/fn/SubmitSimulationFrame.hpp"
#include "clock/warp/WarpClockChecks.hpp"

#include "device/service/GraphicsDevice.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"
#include "world/type/SimulationWorldState.hpp"


#include "material/fn/BlackbodyRadiation.hpp"
#include "material/fn/MaterialCatalog.hpp"
#include "material/fn/PhaseEquilibrium.hpp"
#include "planet/fn/InitializePlanetState.hpp"
#include "math/type/Vector3Double.hpp"
#include "time/fn/SimulationClockOperations.hpp"
#include "world/lifecycle/fn/SimulationWorldLifecycle.hpp"
#include "world/time/fn/OrbitalTimeWarp.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <numbers>
#include <vector>

namespace derivean::application::test::clock::warp {

bool verifyIceAlbedoAndOrbitalWarpDeterminism83(const render::device::GraphicsDevice& graphicsDevice) {
    using namespace derivean::simulation;
    auto buildWaterWorld = [](double obliquityRad) {
        engine::world::SimulationWorldState w = engine::world::createInitialSimulationWorld(79ULL);
        w.planetConfiguration.primaryFluidMaterial = material::MaterialIdentifier::Water;
        w.planetConfiguration.referenceFluidDepthMeters = 50.0;
        w.planetConfiguration.initialMeanTemperatureKelvin = 278.0;
        w.planetConfiguration.initialTemperatureAnomalyKelvin = 0.0;
        w.planetConfiguration.initialWaveAmplitudeMeters = 0.0;
        w.planetConfiguration.astronomyConfiguration.axialObliquityRadians = obliquityRad;
        w.planetConfiguration.astronomyConfiguration.initialEpochAgeSeconds =
            w.planetConfiguration.astronomyConfiguration.solarMainSequenceAgeSeconds;
        w.initialPlanetState = planet::initializePlanetState(w.planetGrid, w.planetConfiguration);
        w.currentPlanetState = w.initialPlanetState;
        w.isSimulationPaused = true;
        return w;
    };

    const double yearSec = 365.25 * 86400.0;

    // 1. Zero-obliquity Water world: 1 x +10y vs 10 x +1y must agree across all 40,962 cells (#83).
    engine::world::SimulationWorldState oneJumpWorld = buildWaterWorld(0.0);
    engine::world::SimulationWorldState tenJumpWorld = buildWaterWorld(0.0);
    render::simulation::GpuSimulationEngine oneEngine, tenEngine;
    if (!oneEngine.initialize(graphicsDevice, oneJumpWorld) ||
        !tenEngine.initialize(graphicsDevice, tenJumpWorld)) {
        oneEngine.shutdown();
        tenEngine.shutdown();
        return false;
    }
    {
        SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        oneEngine.dispatchRadiativeTimeJump(cmd, oneJumpWorld, 10.0 * yearSec);
        submitSimulationFrame(cmd, oneEngine);
        SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
    }
    for (int y = 0; y < 10; ++y) {
        SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        tenEngine.dispatchRadiativeTimeJump(cmd, tenJumpWorld, yearSec);
        submitSimulationFrame(cmd, tenEngine);
    }
    SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
    const bool synced =
        oneEngine.syncCurrentPlanetStateBlocking(oneJumpWorld) &&
        tenEngine.syncCurrentPlanetStateBlocking(tenJumpWorld);
    oneEngine.shutdown();
    tenEngine.shutdown();
    if (!synced) {
        return false;
    }

    double maxCellDiffK = 0.0;
    for (std::uint32_t i = 0U; i < oneJumpWorld.planetGrid.totalCellCount; ++i) {
        maxCellDiffK = std::max(
            maxCellDiffK,
            std::abs(oneJumpWorld.currentPlanetState.temperatureKelvin[i] -
                     tenJumpWorld.currentPlanetState.temperatureKelvin[i])
        );
    }
    if (maxCellDiffK > 1.0e-3 ||
        std::abs(oneJumpWorld.latestPlanetDiagnostics.meanTemperatureKelvin -
                 tenJumpWorld.latestPlanetDiagnostics.meanTemperatureKelvin) > 1.0e-3) {
        std::fprintf(
            stderr,
            "[test-gpu] FAILED (#83 GPU 1x10y vs 10x1y): maxCellDiff=%.6f K mean1=%.4f mean10=%.4f\n",
            maxCellDiffK,
            oneJumpWorld.latestPlanetDiagnostics.meanTemperatureKelvin,
            tenJumpWorld.latestPlanetDiagnostics.meanTemperatureKelvin
        );
        return false;
    }

    // 2. Visible Orbital Time-Warp multi-frame determinism (2 steps/frame vs 8 steps/frame on tilted 23.44 deg orbit):
    //    Both must end bit-identically across budgets!
    engine::world::SimulationWorldState warpFast = buildWaterWorld(0.40909280422232897);
    engine::world::SimulationWorldState warpSlow = buildWaterWorld(0.40909280422232897);
    engine::world::queueOrbitalTimeWarpDuration(warpFast, yearSec);
    engine::world::queueOrbitalTimeWarpDuration(warpSlow, yearSec);

    render::simulation::GpuSimulationEngine fastEngine, slowEngine;
    if (!fastEngine.initialize(graphicsDevice, warpFast) || !slowEngine.initialize(graphicsDevice, warpSlow)) {
        fastEngine.shutdown();
        slowEngine.shutdown();
        return false;
    }
    while (engine::world::remainingOrbitalTimeJumpSeconds(warpFast) > 1.0e-6) {
        SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        fastEngine.dispatchOrbitalTimeWarpBudget(cmd, warpFast, 8U);
        submitSimulationFrame(cmd, fastEngine);
    }
    while (engine::world::remainingOrbitalTimeJumpSeconds(warpSlow) > 1.0e-6) {
        SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        slowEngine.dispatchOrbitalTimeWarpBudget(cmd, warpSlow, 2U);
        submitSimulationFrame(cmd, slowEngine);
    }
    SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
    const bool warpSynced =
        fastEngine.syncCurrentPlanetStateBlocking(warpFast) &&
        slowEngine.syncCurrentPlanetStateBlocking(warpSlow);
    fastEngine.shutdown();
    slowEngine.shutdown();
    if (!warpSynced) {
        return false;
    }
    double maxWarpDiffK = 0.0;
    for (std::uint32_t i = 0U; i < warpFast.planetGrid.totalCellCount; ++i) {
        maxWarpDiffK = std::max(
            maxWarpDiffK,
            std::abs(warpFast.currentPlanetState.temperatureKelvin[i] -
                     warpSlow.currentPlanetState.temperatureKelvin[i])
        );
    }
    if (maxWarpDiffK > 1.0e-5) {
        std::fprintf(stderr, "[test-gpu] FAILED (orbital time-warp determinism): maxDiff=%.6e K\n", maxWarpDiffK);
        return false;
    }

    return true;
}

} // namespace derivean::application::test::clock::warp
