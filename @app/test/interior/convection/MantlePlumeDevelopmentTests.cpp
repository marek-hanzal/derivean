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

// 4. Slice 4.2b (#106): GPU emergent 2-layer Rayleigh-Benard mantle convection, self-nucleating volcanic
//    hotspots, conservative lateral diffusion, and emergent crustal remelting on 40,962 SCVT cells.
bool verifyMantlePlumeDevelopment(const render::device::GraphicsDevice& graphicsDevice) {
    using namespace derivean::simulation;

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
    return true;
}

} // namespace derivean::application::test::interior::convection
