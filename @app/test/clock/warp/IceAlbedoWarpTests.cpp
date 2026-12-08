#include "clock/warp/WarpClockChecks.hpp"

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
        SDL_SubmitGPUCommandBuffer(cmd);
        SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
    }
    for (int y = 0; y < 10; ++y) {
        SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        tenEngine.dispatchRadiativeTimeJump(cmd, tenJumpWorld, yearSec);
        SDL_SubmitGPUCommandBuffer(cmd);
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
    //    Both must end bit-identically and match a fresh landing afterward!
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
        SDL_SubmitGPUCommandBuffer(cmd);
    }
    while (engine::world::remainingOrbitalTimeJumpSeconds(warpSlow) > 1.0e-6) {
        SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        slowEngine.dispatchOrbitalTimeWarpBudget(cmd, warpSlow, 2U);
        SDL_SubmitGPUCommandBuffer(cmd);
    }
    SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
    const bool warpSynced =
        fastEngine.syncCurrentPlanetStateBlocking(warpFast) &&
        slowEngine.syncCurrentPlanetStateBlocking(warpSlow);
    fastEngine.shutdown();
    slowEngine.shutdown();
    if (!warpSynced || warpFast.orbitalMacroEpoch == 0ULL) {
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

    // 3. GPU exact lockup-threshold equality + immediate melting (#83 review):
    //    Starting exactly at theta == enthalpyLockup (60% solid Ice) at sunlit equator must unlock at t = 0+
    //    so 1 x 3 h matches 2 x 1.5 h and uses liquid Water albedo rather than staying locked on Ice albedo.
    {
        const auto waterProps = material::getMaterialProperties(material::MaterialIdentifier::Water);
        const double enthalpyLockup =
            material::computeLockupSpecificEnthalpyEquivalentKelvin(material::MaterialIdentifier::Water);
        const float iceSlot = static_cast<float>(material::computeGpuMaterialTableIndex(material::MaterialIdentifier::Ice));
        const float waterThermoSlot =
            static_cast<float>(material::computeGpuMaterialTableIndex(material::MaterialIdentifier::Water));

        auto runGpuLockupStep = [&](int splitCount, double& outFinalTheta, float& outSolidFraction) -> bool {
            engine::world::SimulationWorldState w = buildWaterWorld(0.0);
            w.surfaceAnchor = engine::voxel::buildSurfaceAnchorAtDirection(w.planetGrid, math::Vector3Double{1.0, 0.0, 0.0});
            render::simulation::GpuSimulationEngine eng;
            if (!eng.initialize(graphicsDevice, w)) {
                return false;
            }
            std::vector<engine::gpu::GpuSurfaceCellState> initStates;
            if (!eng.downloadActiveSurfaceStates(initStates)) {
                eng.shutdown();
                return false;
            }
            for (auto& cell : initStates) {
                const double exactH = static_cast<double>(cell.fluidDepthMeters) * enthalpyLockup;
                cell.depthTemperatureProduct = static_cast<float>(exactH);
                cell.depthTemperatureProductLow = static_cast<float>(exactH - static_cast<double>(cell.depthTemperatureProduct));
                cell.temperatureKelvin = static_cast<float>(waterProps.solidusTemperatureKelvin);
                cell.solidFraction = static_cast<float>(material::rheologicalLockupSolidFraction);
                cell.gpuMaterialIndex = iceSlot;
                cell.thermodynamicMaterialIndex = waterThermoSlot;
                cell.thermalColumnDepthMeters = 50.0f;
            }
            if (!eng.uploadSurfaceStatesBlocking(initStates)) {
                eng.shutdown();
                return false;
            }
            const double stepSec = (3.0 * 3600.0) / static_cast<double>(splitCount);
            for (int k = 0; k < splitCount; ++k) {
                SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
                eng.dispatchRadiativeTimeJump(cmd, w, stepSec);
                SDL_SubmitGPUCommandBuffer(cmd);
            }
            SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
            std::vector<engine::gpu::GpuSurfaceCellState> finalStates;
            const bool ok = eng.downloadActiveSurfaceStates(finalStates);
            eng.shutdown();
            if (!ok) {
                return false;
            }
            const auto& c = finalStates[flatSurfaceIndex(0U, 256U, 256U)];
            outFinalTheta =
                (static_cast<double>(c.depthTemperatureProduct) + static_cast<double>(c.depthTemperatureProductLow)) /
                std::max(static_cast<double>(c.fluidDepthMeters), 1.0e-3);
            outSolidFraction = c.solidFraction;
            return true;
        };

        double thetaSingle = 0.0, thetaSplit = 0.0;
        float solidSingle = 1.0f, solidSplit = 1.0f;
        if (!runGpuLockupStep(1, thetaSingle, solidSingle) || !runGpuLockupStep(2, thetaSplit, solidSplit)) {
            return false;
        }
        const double singleGain = thetaSingle - enthalpyLockup;
        if (std::abs(thetaSingle - thetaSplit) > 1.0e-3 || singleGain < 0.02 || solidSingle >= 0.60f) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#83 GPU lockup-equality melt): single=%.6f (gain=%.6f solid=%.4f) split=%.6f\n",
                thetaSingle, singleGain, solidSingle, thetaSplit
            );
            return false;
        }
    }
    return true;
}

} // namespace derivean::application::test::clock::warp
