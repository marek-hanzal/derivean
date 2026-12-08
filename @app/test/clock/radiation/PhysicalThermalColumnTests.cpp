#include "clock/radiation/RadiationClockChecks.hpp"

#include "device/service/GraphicsDevice.hpp"
#include "gpu/constant/GpuSurfaceDomainConstants.hpp"
#include "gpu/type/GpuSurfaceCellState.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"
#include "surface/fixture/SurfaceCellIndex.hpp"
#include "world/type/SimulationWorldState.hpp"


#include "material/fn/BlackbodyRadiation.hpp"
#include "material/fn/MaterialCatalog.hpp"
#include "material/fn/PhaseEquilibrium.hpp"
#include "planet/fn/InitializePlanetState.hpp"
#include "planet/inspection/fn/SampleContinuousPlanet.hpp"
#include "math/type/Vector3Double.hpp"
#include "time/fn/SimulationClockOperations.hpp"
#include "voxel/fn/SurfaceAnchorFunctions.hpp"
#include "world/lifecycle/fn/SimulationWorldLifecycle.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <numbers>
#include <vector>

namespace derivean::application::test::clock::radiation {

bool verifyPhysicalThermalColumnDepthAcrossDomains85(const render::device::GraphicsDevice& graphicsDevice) {
    using namespace derivean::simulation;
    engine::world::SimulationWorldState world = engine::world::createInitialSimulationWorld(79ULL);
    world.planetConfiguration.primaryFluidMaterial = material::MaterialIdentifier::Water;
    world.planetConfiguration.referenceFluidDepthMeters = 50.0;
    world.planetConfiguration.initialMeanTemperatureKelvin = 278.0;
    world.planetConfiguration.initialTemperatureAnomalyKelvin = 0.0;
    world.planetConfiguration.initialWaveAmplitudeMeters = 0.0;
    world.planetConfiguration.astronomyConfiguration.enableSolarInsolation = false;
    world.planetConfiguration.interiorConfiguration.enableInteriorGeothermalHeat = false;
    world.planetConfiguration.interiorConfiguration.enableRadiogenicDecay = false;
    world.initialPlanetState = planet::initializePlanetState(world.planetGrid, world.planetConfiguration);
    world.currentPlanetState = world.initialPlanetState;
    world.surfaceAnchor = engine::voxel::buildSurfaceAnchorAtDirection(world.planetGrid, math::Vector3Double{1.0, 0.0, 0.0});
    world.isSimulationPaused = true;

    render::simulation::GpuSimulationEngine engine;
    if (!engine.initialize(graphicsDevice, world)) {
        return false;
    }
    const double yearSec = 365.25 * 86400.0;
    for (int y = 0; y < 2; ++y) {
        SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        world.pendingRadiativeTimeJumpSeconds = yearSec;
        engine.dispatchFrameSimulation(cmd, world, 0.0, glm::vec3{0.0f, 2.0f, 0.0f}, glm::vec3{0.0f, -1.0f, 0.0f}, false);
        SDL_SubmitGPUCommandBuffer(cmd);
    }
    SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
    if (!engine.syncCurrentPlanetStateBlocking(world)) {
        engine.shutdown();
        return false;
    }
    std::vector<engine::gpu::GpuSurfaceCellState> states;
    const bool downloaded = engine.downloadActiveSurfaceStates(states);
    engine.shutdown();
    if (!downloaded) {
        return false;
    }

    const auto planetSample = planet::samplePlanetContinuousAtDirection(
        world.planetGrid, world.planetConfiguration, world.currentPlanetState, world.surfaceAnchor.anchorDirection
    );
    const double planetTheta = planetSample.specificEnthalpyEquivalentKelvin;
    for (std::uint32_t d = 0U; d < engine::gpu::gpuSurfaceDomainCount; ++d) {
        const auto& cell = states[flatSurfaceIndex(d, 256U, 256U)];
        const double cellTheta =
            (static_cast<double>(cell.depthTemperatureProduct) + static_cast<double>(cell.depthTemperatureProductLow)) /
            std::max(static_cast<double>(cell.fluidDepthMeters), 1.0e-3);
        if (std::abs(cellTheta - planetTheta) > 0.05 ||
            std::abs(static_cast<double>(cell.solidFraction) - planetSample.solidFraction) > 1.0e-3) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#85 domain %u vs 50 m planet): cellTheta=%.4f (planet %.4f) solid=%.4f (planet %.4f)\n",
                d, cellTheta, planetTheta, cell.solidFraction, planetSample.solidFraction
            );
            return false;
        }
    }
    return true;
}

} // namespace derivean::application::test::clock::radiation
