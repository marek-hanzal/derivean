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

// 5. Regression (#93 review): Liquid 280 K Water must NEVER melt silicate rock crust on GPU.
bool verifyCoolWaterDoesNotMeltCrust(const render::device::GraphicsDevice& graphicsDevice) {
    using namespace derivean::simulation;

    auto runWaterCrustCase = [&](double mantleTempKelvin, double& outCrustMeters, double& outWaterTempKelvin,
                                 double& outGeoFlux, double& outBudgetDrift) -> bool {
        engine::world::SimulationWorldState w = engine::world::createInitialSimulationWorld(93ULL);
        w.planetConfiguration.primaryFluidMaterial = material::MaterialIdentifier::Water;
        w.planetConfiguration.referenceFluidDepthMeters = 50.0;
        w.planetConfiguration.initialWaveAmplitudeMeters = 0.0;
        w.planetConfiguration.initialTemperatureAnomalyKelvin = 0.0;
        w.planetConfiguration.initialMeanTemperatureKelvin = 280.0;
        w.planetConfiguration.enableRadiativeCoolingToSpace = false;
        w.planetConfiguration.astronomyConfiguration.enableSolarInsolation = false;
        w.planetConfiguration.interiorConfiguration.enableRadiogenicDecay = false;
        w.planetConfiguration.interiorConfiguration.enableMantleConvectionAndPlumes = false;
        w.planetConfiguration.interiorConfiguration.initialMantlePotentialTemperatureKelvin = mantleTempKelvin;
        w.planetConfiguration.interiorConfiguration.initialCrustThicknessMeters = 20.0;
        w.initialPlanetState = planet::initializePlanetState(w.planetGrid, w.planetConfiguration);
        w.currentPlanetState = w.initialPlanetState;
        w.isSimulationPaused = true;

        render::simulation::GpuSimulationEngine eng;
        if (!eng.initialize(graphicsDevice, w)) {
            return false;
        }
        {
            SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            eng.dispatchRadiativeTimeJump(cmd, w, 10.0 * interiorJulianYearSeconds);
            SDL_SubmitGPUCommandBuffer(cmd);
            SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
        }
        const bool synced = eng.syncCurrentPlanetStateBlocking(w);
        eng.shutdown();
        if (!synced) {
            return false;
        }
        outCrustMeters = w.latestPlanetDiagnostics.meanCrustThicknessMeters;
        outWaterTempKelvin = w.latestPlanetDiagnostics.meanTemperatureKelvin;
        outGeoFlux = w.latestPlanetDiagnostics.meanBasalGeothermalFluxWattsPerSquareMeter;
        outBudgetDrift = w.latestPlanetDiagnostics.relativeEnergyBudgetDrift;
        return true;
    };

    double isoCrust = 0.0, isoTemp = 0.0, isoFlux = 0.0, isoDrift = 0.0;
    double hotCrust = 0.0, hotTemp = 0.0, hotFlux = 0.0, hotDrift = 0.0;
    if (!runWaterCrustCase(280.0, isoCrust, isoTemp, isoFlux, isoDrift) ||
        !runWaterCrustCase(2250.0, hotCrust, hotTemp, hotFlux, hotDrift)) {
        return false;
    }
    if (std::abs(isoCrust - 20.0) > 1.0e-4 ||
        std::abs(isoTemp - 280.0) > 1.0e-4 ||
        std::abs(isoFlux) > 1.0e-6 ||
        hotCrust <= 30.0 || hotCrust >= 35.0 ||
        hotTemp <= 280.0 ||
        std::abs(hotDrift) > 1.0e-10) {
        std::fprintf(
            stderr,
            "[test-gpu] FAILED (#93 review GPU Water crust): iso(crust=%.4f T=%.4f flux=%.3e) hot(crust=%.4f T=%.4f drift=%+.3e)\n",
            isoCrust, isoTemp, isoFlux, hotCrust, hotTemp, hotDrift
        );
        return false;
    }
    return true;
}

} // namespace derivean::application::test::interior::conduction
