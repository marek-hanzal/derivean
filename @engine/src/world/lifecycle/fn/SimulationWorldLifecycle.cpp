#include "world/lifecycle/fn/SimulationWorldLifecycle.hpp"
#include "world/type/SimulationWorldState.hpp"

#include "planet/fn/InitializePlanetState.hpp"
#include "planet/diagnostics/fn/ComputePlanetDiagnostics.hpp"
#include "sphere/fn/BuildVoronoiSphereGrid.hpp"
#include "threading/type/ThreadQualityOfService.hpp"
#include "world/time/fn/CancelOrbitalTimeWarp.hpp"

#include <memory>

namespace derivean::engine::world {

SimulationWorldState createInitialSimulationWorld(std::uint64_t randomSeed) {
    SimulationWorldState worldState{};
    worldState.planetConfiguration.randomSeed = randomSeed;
    worldState.performanceThreadPool = std::make_unique<threading::NativeThreadPool>(
        threading::ThreadQualityOfService::PerformanceCore
    );
    worldState.efficiencyThreadPool = std::make_unique<threading::NativeThreadPool>(
        threading::ThreadQualityOfService::EfficiencyCore
    );

    worldState.planetGrid = simulation::sphere::buildVoronoiSphereGrid(
        worldState.planetConfiguration.targetCellSpacingKilometers,
        worldState.planetConfiguration.planetRadiusMeters,
        worldState.planetConfiguration.lloydRelaxationIterations
    );
    worldState.initialPlanetState = simulation::planet::initializePlanetState(
        worldState.planetGrid,
        worldState.planetConfiguration
    );
    worldState.currentPlanetState = worldState.initialPlanetState;
    worldState.lastSynchronizedPlanetClock = simulation::time::SimulationClock{};
    worldState.lastSyncedPlanetTimeSeconds = 0.0;
    worldState.latestPlanetDiagnostics = simulation::planet::computePlanetDiagnostics(
        worldState.planetGrid,
        worldState.planetConfiguration,
        worldState.initialPlanetState
    );

    return worldState;
}

void resetSimulationWorld(SimulationWorldState& worldState) {
    if (!worldState.planetGrid.cellDirections.empty()) {
        worldState.initialPlanetState = simulation::planet::initializePlanetState(
            worldState.planetGrid,
            worldState.planetConfiguration
        );
    }
    worldState.elapsedSimulationClock = simulation::time::SimulationClock{};
    worldState.elapsedSimulationSeconds = 0.0;
    worldState.completedSimulationSteps = 0ULL;
    worldState.pendingSingleStepCount = 0U;
    worldState.pendingRadiativeTimeJumpSeconds = 0.0;
    worldState.microStepAccumulatorSeconds = 0.0;
    cancelOrbitalTimeWarp(worldState);
    worldState.requiresGpuPlanetReset = true;
}

} // namespace derivean::engine::world
