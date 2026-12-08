#include "runner/fn/SubmitSimulationFrame.hpp"
// The same solar arc fixture compares initial irradiance, live steps, and the short-arc GPU integral across backend tolerances (260 lines).
#include "clock/solar/SolarClockChecks.hpp"
#include "sphere/location/fn/LocateDelaunayCell.hpp"

#include "device/service/GraphicsDevice.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"
#include "world/type/SimulationWorldState.hpp"

#include "astronomy/fn/PlanetaryAstronomy.hpp"

#include "material/fn/BlackbodyRadiation.hpp"
#include "material/fn/MaterialCatalog.hpp"
#include "material/fn/PhaseEquilibrium.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"
#include "planet/fn/InitializePlanetState.hpp"
#include "math/type/Vector3Double.hpp"
#include "time/fn/SimulationClockOperations.hpp"
#include "world/lifecycle/fn/SimulationWorldLifecycle.hpp"
#include "world/time/fn/WorldSimulationClock.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <numbers>
#include <vector>

namespace derivean::application::test::clock::solar {

bool verifyContinuousSolarArcGpu80(const render::device::GraphicsDevice& graphicsDevice) {
    using namespace derivean::simulation;
    auto buildSolarWorld = []() {
        engine::world::SimulationWorldState w = engine::world::createInitialSimulationWorld(79ULL);
        w.planetConfiguration.primaryFluidMaterial = material::MaterialIdentifier::Water;
        w.planetConfiguration.referenceFluidDepthMeters = 50.0;
        w.planetConfiguration.initialMeanTemperatureKelvin = 280.0;
        w.planetConfiguration.initialTemperatureAnomalyKelvin = 0.0;
        w.planetConfiguration.initialWaveAmplitudeMeters = 0.0;
        w.planetConfiguration.astronomyConfiguration.axialObliquityRadians = 0.0;
        w.planetConfiguration.astronomyConfiguration.initialEpochAgeSeconds =
            w.planetConfiguration.astronomyConfiguration.solarMainSequenceAgeSeconds;
        w.initialPlanetState = planet::initializePlanetState(w.planetGrid, w.planetConfiguration);
        w.currentPlanetState = w.initialPlanetState;
        w.isSimulationPaused = true;
        return w;
    };

    engine::world::SimulationWorldState world300 = buildSolarWorld();
    engine::world::SimulationWorldState world301 = buildSolarWorld();
    const auto astro0 = astronomy::evaluatePlanetaryAstronomy(world300.planetConfiguration.astronomyConfiguration, 0.0);
    const std::uint32_t antisolarCell = sphere::locateVoronoiCell(
        world300.planetGrid,
        math::Vector3Double{
            -astro0.sunDirectionUnit.coordinateX,
            -astro0.sunDirectionUnit.coordinateY,
            -astro0.sunDirectionUnit.coordinateZ,
        }
    );

    render::simulation::GpuSimulationEngine eng300, eng301;
    if (!eng300.initialize(graphicsDevice, world300) || !eng301.initialize(graphicsDevice, world301)) {
        eng300.shutdown();
        eng301.shutdown();
        return false;
    }
    {
        SDL_GPUCommandBuffer* cmd300 = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        eng300.dispatchRadiativeTimeJump(cmd300, world300, 300.0);
        submitSimulationFrame(cmd300, eng300);

        SDL_GPUCommandBuffer* cmd301 = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        eng301.dispatchRadiativeTimeJump(cmd301, world301, 301.0);
        submitSimulationFrame(cmd301, eng301);
        SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
    }
    const bool syncedShort =
        eng300.syncCurrentPlanetStateBlocking(world300) &&
        eng301.syncCurrentPlanetStateBlocking(world301);
    eng300.shutdown();
    eng301.shutdown();
    if (!syncedShort) {
        return false;
    }

    const double initialDarkTheta =
        world300.initialPlanetState.depthTemperatureProduct[antisolarCell] /
        std::max(world300.initialPlanetState.fluidDepthMeters[antisolarCell], 1.0e-3);
    const double darkTheta300 =
        world300.currentPlanetState.depthTemperatureProduct[antisolarCell] /
        std::max(world300.currentPlanetState.fluidDepthMeters[antisolarCell], 1.0e-3);
    const double darkTheta301 =
        world301.currentPlanetState.depthTemperatureProduct[antisolarCell] /
        std::max(world301.currentPlanetState.fluidDepthMeters[antisolarCell], 1.0e-3);
    if (darkTheta300 >= initialDarkTheta || darkTheta301 >= darkTheta300 ||
        std::abs(darkTheta301 - darkTheta300) > 1.0e-4) {
        std::fprintf(
            stderr,
            "[test-gpu] FAILED (#80 GPU dark-side 300s/301s continuity): init=%.9f dark300=%.9f dark301=%.9f\n",
            initialDarkTheta, darkTheta300, darkTheta301
        );
        return false;
    }

    // Compare GPU 1 x +1d vs 288 x 300 s across all 40,962 planet cells (#80).
    engine::world::SimulationWorldState daySingle = buildSolarWorld();
    engine::world::SimulationWorldState dayChunked = buildSolarWorld();
    render::simulation::GpuSimulationEngine engDay, engChunked;
    if (!engDay.initialize(graphicsDevice, daySingle) || !engChunked.initialize(graphicsDevice, dayChunked)) {
        engDay.shutdown();
        engChunked.shutdown();
        return false;
    }
    {
        SDL_GPUCommandBuffer* cmdDay = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        engDay.dispatchRadiativeTimeJump(cmdDay, daySingle, 86400.0);
        submitSimulationFrame(cmdDay, engDay);
    }
    for (int batch = 0; batch < 12; ++batch) {
        SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        for (int s = 0; s < 24; ++s) {
            engChunked.dispatchRadiativeTimeJump(cmd, dayChunked, 300.0);
        }
        submitSimulationFrame(cmd, engChunked);
    }
    SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
    const bool syncedDay =
        engDay.syncCurrentPlanetStateBlocking(daySingle) &&
        engChunked.syncCurrentPlanetStateBlocking(dayChunked);
    engDay.shutdown();
    engChunked.shutdown();
    if (!syncedDay) {
        return false;
    }
    double maxDayDiffK = 0.0;
    for (std::uint32_t i = 0U; i < daySingle.planetGrid.totalCellCount; ++i) {
        maxDayDiffK = std::max(
            maxDayDiffK,
            std::abs(daySingle.currentPlanetState.temperatureKelvin[i] -
                     dayChunked.currentPlanetState.temperatureKelvin[i])
        );
    }
    if (maxDayDiffK > 0.05) {
        std::fprintf(stderr, "[test-gpu] FAILED (#80 GPU 1x+1d vs 288x300s): maxDiff=%.6f K\n", maxDayDiffK);
        return false;
    }

    return true;
}

} // namespace derivean::application::test::clock::solar
