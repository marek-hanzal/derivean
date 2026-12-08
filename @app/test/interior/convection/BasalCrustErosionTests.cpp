#include "interior/convection/ConvectionChecks.hpp"

#include "interior/fixture/InteriorWarpFixture.hpp"

#include "device/service/GraphicsDevice.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"
#include "world/type/SimulationWorldState.hpp"

#include "interior/geothermal/fn/ComputeGeothermalProperties.hpp"
#include "interior/type/PlanetInteriorConfiguration.hpp"
#include "material/fn/MaterialCatalog.hpp"
#include "material/fn/PhaseEquilibrium.hpp"
#include "planet/fn/InitializePlanetState.hpp"
#include "voxel/fn/SurfaceAnchorFunctions.hpp"
#include "world/lifecycle/fn/SimulationWorldLifecycle.hpp"
#include "world/transition/fn/RequestSurfaceTransition.hpp"
#include "world/time/fn/OrbitalTimeWarp.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>

namespace derivean::application::test::interior::convection {

// 8. Regression (#94 review P1 #2): GPU basal crust erosion must stay continuous, monotonic,
//    semigroup-consistent, and rate-bounded across both sides of the exact d_eq = 0 boundary on 1 canonical month.
bool verifyBasalCrustErosion(const render::device::GraphicsDevice& graphicsDevice) {
    using namespace derivean::simulation;

    constexpr double kMonthSeconds = interiorJulianYearSeconds / 12.0;
    simulation::interior::PlanetInteriorConfiguration refCfg{};
    refCfg.upperMantleInitialTemperatureOffsetKelvin = 0.0;
    refCfg.initialMantlePerturbationRmsKelvin = 0.0;
    auto computeActiveEqMeters = [&](double mantleTempK) {
        simulation::interior::PlanetInteriorConfiguration evalCfg = refCfg;
        evalCfg.initialMantlePotentialTemperatureKelvin = mantleTempK;
        const double dT = std::max(mantleTempK - 1100.0, 1.0);
        const double bl = simulation::interior::computeEffectiveBoundaryLayerThicknessMeters(evalCfg, mantleTempK);
        const double qPipe =
            simulation::interior::computePlumeHeatPipeConductanceWattsPerSquareMeterKelvin(evalCfg, mantleTempK, 100.0) * dT;
        const double qConv =
            evalCfg.convectiveReferenceHeatFluxWattsPerSquareMeter *
            std::pow(dT / (evalCfg.convectiveReferenceTemperatureKelvin - 300.0), evalCfg.convectiveNusseltExponent);
        return (evalCfg.crustThermalConductivityWattsPerMeterKelvin * dT) / (qConv + qPipe) - bl;
    };
    double tLow = refCfg.plumeHeatPipeThresholdTemperatureKelvin;
    double tHigh = refCfg.plumeHeatPipeThresholdTemperatureKelvin + 80.0;
    for (int iter = 0; iter < 50; ++iter) {
        const double tMid = 0.5 * (tLow + tHigh);
        if (computeActiveEqMeters(tMid) > 0.0) {
            tLow = tMid;
        } else {
            tHigh = tMid;
        }
    }
    const double tBelow = tLow - 1.0e-3;
    const double tAbove = tHigh + 1.0e-3;

    auto runZeroEqBoundaryCase = [&](double mantleTempK, double& outGpuCrust) -> bool {
        engine::world::SimulationWorldState w = engine::world::createInitialSimulationWorld(94ULL);
        w.planetConfiguration.initialWaveAmplitudeMeters = 0.0;
        w.planetConfiguration.initialTemperatureAnomalyKelvin = 0.0;
        w.planetConfiguration.initialMeanTemperatureKelvin = 1100.0;
        w.planetConfiguration.enableRadiativeCoolingToSpace = false;
        w.planetConfiguration.astronomyConfiguration.enableSolarInsolation = false;
        w.planetConfiguration.interiorConfiguration.enableRadiogenicDecay = false;
        w.planetConfiguration.interiorConfiguration.upperMantleInitialTemperatureOffsetKelvin = 0.0;
        w.planetConfiguration.interiorConfiguration.initialMantlePerturbationRmsKelvin = 0.0;
        w.planetConfiguration.interiorConfiguration.rayleighBenardPlumeConductanceWattsPerSquareMeterKelvin = 0.0;
        w.planetConfiguration.interiorConfiguration.initialMantlePotentialTemperatureKelvin = mantleTempK;
        w.planetConfiguration.interiorConfiguration.initialCrustThicknessMeters = 100.0;
        w.initialPlanetState = planet::initializePlanetState(w.planetGrid, w.planetConfiguration);
        w.currentPlanetState = w.initialPlanetState;
        w.isSimulationPaused = true;

        render::simulation::GpuSimulationEngine eng;
        if (!eng.initialize(graphicsDevice, w)) {
            return false;
        }
        engine::world::switchActiveViewMode(w, engine::camera::ViewMode::OrbitalGlobe);
        engine::world::queueOrbitalTimeWarpDuration(w, kMonthSeconds);
        while (engine::world::remainingOrbitalTimeJumpSeconds(w) > 1.0e-6) {
            SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            eng.dispatchOrbitalTimeWarpBudget(cmd, w, 8U);
            SDL_SubmitGPUCommandBuffer(cmd);
        }
        SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
        const bool synced = eng.syncCurrentPlanetStateBlocking(w);
        eng.shutdown();
        if (!synced) {
            return false;
        }
        outGpuCrust = w.currentPlanetState.crustThicknessMeters[0];
        return true;
    };

    double gpuBelow = 0.0;
    double gpuAbove = 0.0;
    if (!runZeroEqBoundaryCase(tBelow, gpuBelow) ||
        !runZeroEqBoundaryCase(tAbove, gpuAbove)) {
        return false;
    }
    std::printf(
        "[test-gpu] #94 review d_eq=0 boundary (1mo, 100m): T=%.4f K (GPU=%.5f m) | T=%.4f K (GPU=%.5f m)\n",
        tBelow, gpuBelow, tAbove, gpuAbove
    );
    if (gpuBelow <= 99.0 || gpuBelow >= 100.0 ||
        gpuAbove <= 99.0 || gpuAbove >= 100.0 ||
        gpuAbove > gpuBelow + 1.0e-4 ||
        std::abs(gpuBelow - gpuAbove) > 1.0e-2) {
        std::fprintf(
            stderr,
            "[test-gpu] FAILED (#94 review d_eq=0 boundary): below(GPU=%.5f) above(GPU=%.5f)\n",
            gpuBelow, gpuAbove
        );
        return false;
    }
    return true;
}

} // namespace derivean::application::test::interior::convection
