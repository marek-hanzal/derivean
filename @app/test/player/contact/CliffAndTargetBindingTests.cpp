#include "gpu/type/GpuSurfaceCellState.hpp"
#include "player/fixture/PlayerFootprintScenarios.hpp"

#include "player/fixture/SolidPlayerFixture.hpp"

#include "simulation/service/GpuSimulationEngine.hpp"
#include "world/type/SimulationWorldState.hpp"

#include <cstdio>

namespace derivean::application::test::player_contract::contact {

bool verifyCliffAndTargetBinding(
    const render::device::GraphicsDevice& graphicsDevice,
    engine::world::SimulationWorldState& gpuWorld,
    render::simulation::GpuSimulationEngine& simulationEngine
) {
    using namespace derivean::engine;

    std::vector<gpu::GpuSurfaceCellState> solidStates;
    if (!simulationEngine.downloadActiveSurfaceStates(solidStates)) {
        simulationEngine.shutdown();
        return false;
    }
    const SolidPlayerFixture fixture{
        graphicsDevice, gpuWorld, simulationEngine, solidStates, gpuWorld.cameraState.eyeHeightAboveSurfaceMeters
    };
    if (!contact::verifyCliffAndCornerContact(fixture) ||
        !teleport::verifyTeleportDistanceAndRay(fixture) ||
        !contact::verifyHighSpeedCliffContact(fixture) ||
        !teleport::verifyTurningTeleport(fixture) ||
        !contact::verifyThinCliffSweep(fixture) ||
        !teleport::verifyTeleportReanchor(fixture) ||
        !probe::verifyStaleAnchorProbe(fixture) ||
        !probe::verifyFullRingAnchorProbe(fixture)) {
        return false;
    }

    std::printf(
        "[test-gpu] #110 review follow-up (1-voxel cliff / click+reanchor / stale-gen readback / full-ring recycle): PASS\n"
    );
    return true;
}

} // namespace derivean::application::test::player_contract::contact
