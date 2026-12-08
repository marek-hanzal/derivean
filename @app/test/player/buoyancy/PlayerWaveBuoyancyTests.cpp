#include "player/buoyancy/BuoyancyChecks.hpp"

#include "player/fixture/PlayerWaveFixture.hpp"
#include "player/fixture/PlayerWaveScenarios.hpp"

#include "device/service/GraphicsDevice.hpp"
#include "world/type/SimulationWorldState.hpp"

#include "camera/fn/CameraOperations.hpp"
#include "gpu/constant/GpuSurfaceDomainConstants.hpp"
#include "material/type/MaterialIdentifier.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"
#include "world/lifecycle/fn/SimulationWorldLifecycle.hpp"
#include "world/transition/fn/RequestSurfaceTransition.hpp"

#include <SDL3/SDL_gpu.h>
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <numbers>
#include <vector>

namespace derivean::application::test::player_contract::buoyancy {

bool verifyPlayerWaveBuoyancy(const render::device::GraphicsDevice& graphicsDevice) {
    using namespace derivean::engine;

    world::SimulationWorldState waveWorld = world::createInitialSimulationWorld(42ULL);
    world::switchActiveViewMode(waveWorld, camera::ViewMode::SurfaceVoxels);
    render::simulation::GpuSimulationEngine waveEngine;
    if (!waveEngine.initialize(graphicsDevice, waveWorld)) {
        return false;
    }

    const float eyeHeightMeters = waveWorld.cameraState.eyeHeightAboveSurfaceMeters;
    const float planetReferenceDepthMeters =
        static_cast<float>(waveWorld.planetConfiguration.referenceFluidDepthMeters);
    const float magmaMaterialSlot = static_cast<float>(
        derivean::simulation::material::computeGpuMaterialTableIndex(
            derivean::simulation::material::makeMoltenMaterial(
                derivean::simulation::material::MaterialIdentifier::Peridotite
            )
        )
    );
    const float waterMaterialSlot = static_cast<float>(
        derivean::simulation::material::computeGpuMaterialTableIndex(
            derivean::simulation::material::MaterialIdentifier::Water
        )
    );

    const PlayerWaveFixture fixture{graphicsDevice, waveWorld, waveEngine, eyeHeightMeters,
        planetReferenceDepthMeters, magmaMaterialSlot, waterMaterialSlot};
    if (!(player_contract::waves::verifyMoltenWaveFooting(fixture) &&
           player_contract::waves::verifyFlyingWaveCrest(fixture) &&
           player_contract::buoyancy::verifyMaterialBuoyancy(fixture) &&
           player_contract::support::verifyRisingSolidSupport(fixture) &&
           player_contract::submergence::verifySubmergedFluidUnderside(fixture) &&
           player_contract::waves::verifyNarrowWaveSweep(fixture) &&
           player_contract::submergence::verifyNearPlaneLiquidCoverage(fixture) &&
           player_contract::buoyancy::verifyAccidentalSubmergence(fixture))) {
        return false;
    }
    waveEngine.shutdown();
    return true;
}

} // namespace derivean::application::test::player_contract::buoyancy
