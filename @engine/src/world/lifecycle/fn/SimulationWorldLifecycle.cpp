#include "world/lifecycle/fn/SimulationWorldLifecycle.hpp"
#include "world/type/SimulationWorldState.hpp"
#include "math/type/Vector3Double.hpp"

#include "planet/fn/InitializePlanetState.hpp"
#include "planet/diagnostics/fn/ComputePlanetDiagnostics.hpp"
#include "planet/inspection/fn/SampleContinuousPlanet.hpp"
#include "sphere/fn/BuildVoronoiSphereGrid.hpp"
#include "geography/fn/GeographicCoordinates.hpp"
#include "threading/type/ThreadQualityOfService.hpp"
#include "voxel/fn/SurfaceAnchorFunctions.hpp"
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

    // Consciously preserve the canonical physical default spawn site (14 deg N, 22 deg W in East-positive ECEF).
    const simulation::math::Vector3Double initialLandingDirection =
        simulation::sphere::computeDirectionFromGeographicDegrees(14.0, -22.0);
    worldState.surfaceAnchor = voxel::buildSurfaceAnchorAtDirection(worldState.planetGrid, initialLandingDirection);
    const auto initialLandingSample = simulation::planet::samplePlanetContinuousAtDirection(
        worldState.planetGrid, worldState.planetConfiguration, worldState.initialPlanetState, initialLandingDirection
    );
    worldState.pendingSurfaceTransition = SurfaceLandingTransition{};
    worldState.cameraState.surfacePositionMeters = glm::vec3{
        0.0f,
        static_cast<float>(initialLandingSample.surfaceElevationOffsetMeters) +
            worldState.cameraState.eyeHeightAboveSurfaceMeters,
        0.0f,
    };
    worldState.requiresGpuPlanetReset = true;
    worldState.requiresGpuSurfaceReset = true;
    return worldState;
}

void resetSimulationWorld(SimulationWorldState& worldState) {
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
    worldState.elapsedSimulationClock = simulation::time::SimulationClock{};
    worldState.elapsedSimulationSeconds = 0.0;
    worldState.completedSimulationSteps = 0ULL;
    worldState.pendingSingleStepCount = 0U;
    worldState.pendingRadiativeTimeJumpSeconds = 0.0;
    worldState.microStepAccumulatorSeconds = 0.0;
    cancelOrbitalTimeWarp(worldState);
    worldState.orbitalMacroEpoch = 0ULL;
    worldState.activeSurfaceBufferMacroEpoch = 0ULL;
    worldState.pendingGpuShiftEastMeters = 0.0;
    worldState.pendingGpuShiftNorthMeters = 0.0;
    worldState.pendingSurfaceTransition = SurfaceLandingTransition{};
    worldState.surfaceAnchorGeneration += 1ULL;
    worldState.pendingCrosshairTeleport = false;
    worldState.playerLocomotion.verticalVelocityMetersPerSecond = 0.0f;
    worldState.playerLocomotion.isGrounded = false;
    worldState.playerLocomotion.isIntentionallySubmerged = false;
    worldState.requiresGpuPlanetReset = true;
    worldState.requiresGpuSurfaceReset = true;
}

} // namespace derivean::engine::world
