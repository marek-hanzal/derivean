#include "interior/radiogenic/RadiogenicChecks.hpp"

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

namespace derivean::application::test::interior::radiogenic {

// 3. GPU insulated radiogenic-only deep-time jump (radiative cooling disabled, interior heat enabled).
bool verifyInsulatedRadiogenicWarp(const render::device::GraphicsDevice& graphicsDevice) {
    using namespace derivean::simulation;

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
        insulatedEngine.dispatchRadiativeTimeJump(cmd, insulatedWorld, 10.0 * interiorJulianYearSeconds);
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
        simulation::interior::computeIntervalRadiogenicSpecificEnergyJoulesPerKilogram(
            insIntCfg,
            insulatedWorld.planetConfiguration.astronomyConfiguration.initialEpochAgeSeconds,
            10.0 * interiorJulianYearSeconds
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
    return true;
}

} // namespace derivean::application::test::interior::radiogenic
