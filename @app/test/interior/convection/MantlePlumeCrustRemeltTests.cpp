#include "interior/convection/ConvectionChecks.hpp"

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

namespace derivean::application::test::interior::convection {

bool verifyMantlePlumeCrustRemelt(const render::device::GraphicsDevice& graphicsDevice) {
    using namespace derivean::simulation;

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
    return true;
}

} // namespace derivean::application::test::interior::convection
