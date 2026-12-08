#include "interior/fixture/InteriorWarpFixture.hpp"

#include "device/service/GraphicsDevice.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"
#include "world/transition/fn/RequestSurfaceTransition.hpp"
#include "world/time/fn/OrbitalTimeWarp.hpp"
#include "world/type/SimulationWorldState.hpp"

#include <algorithm>

namespace derivean::application::test::interior {

double computeSurfaceNormalizedBudgetResidual(
    const engine::world::SimulationWorldState& world
) noexcept {
    const auto& diag = world.latestPlanetDiagnostics;
    const double residualJoules =
        (diag.totalThermalEnergyJoules - world.initialPlanetState.initialTotalThermalEnergyJoules) +
        diag.totalMantleEnergyDeltaJoules +
        diag.totalRadiatedEnergyJoules -
        diag.totalAbsorbedSolarEnergyJoules -
        diag.totalRadiogenicEnergyJoules;
    return residualJoules / std::max(world.initialPlanetState.initialTotalThermalEnergyJoules, 1.0);
}

// Advances planet-only multi-year tests through production Orbital Time-Warp (PlanetRadiativeJump on
// 40,962 SCVT cells in 256-step command buffers) without wasting 25x GPU work on discarded surface cells.
void advancePlanetOnlyWarpYears(
    const render::device::GraphicsDevice& graphicsDevice,
    render::simulation::GpuSimulationEngine& engine,
    engine::world::SimulationWorldState& world,
    double deltaYears
) {
    engine::world::switchActiveViewMode(world, engine::camera::ViewMode::OrbitalGlobe);
    engine::world::queueOrbitalTimeWarpDuration(world, deltaYears * (365.25 * 86400.0));
    while (engine::world::remainingOrbitalTimeJumpSeconds(world) > 1.0e-6) {
        SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        const std::uint32_t dispatchedSteps = engine.dispatchOrbitalTimeWarpBudget(cmd, world, 256U);
        SDL_SubmitGPUCommandBuffer(cmd);
        if (dispatchedSteps == 0U) {
            break;
        }
    }
    SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
}

} // namespace derivean::application::test::interior
