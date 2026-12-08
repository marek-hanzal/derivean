#include "interior/diffusion/DiffusionChecks.hpp"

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

namespace derivean::application::test::interior::diffusion {

bool verifyLateralMantleDiffusion(const render::device::GraphicsDevice& graphicsDevice) {
    using namespace derivean::simulation;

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
    return true;
}

} // namespace derivean::application::test::interior::diffusion
