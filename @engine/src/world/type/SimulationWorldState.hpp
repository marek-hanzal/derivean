#pragma once

#include "camera/type/CameraState.hpp"
#include "camera/type/ViewMode.hpp"
#include "gpu/type/GpuSurfaceProbeResult.hpp"
#include "planet/type/PlanetConfiguration.hpp"
#include "planet/type/PlanetDiagnostics.hpp"
#include "planet/type/PlanetState.hpp"
#include "player/type/PlayerLocomotionState.hpp"
#include "sphere/type/VoronoiSphereGrid.hpp"
#include "threading/service/NativeThreadPool.hpp"
#include "time/type/SimulationClock.hpp"
#include "voxel/type/SurfaceAnchor.hpp"
#include "world/type/SurfaceLandingTransition.hpp"

#include <cstdint>
#include <memory>

namespace derivean::engine::world {

struct SimulationWorldState {
    simulation::planet::PlanetConfiguration planetConfiguration;
    simulation::sphere::VoronoiSphereGrid planetGrid;
    simulation::planet::PlanetState initialPlanetState;
    simulation::planet::PlanetState currentPlanetState;
    simulation::planet::PlanetDiagnostics latestPlanetDiagnostics;

    voxel::SurfaceAnchor surfaceAnchor;
    SurfaceLandingTransition pendingSurfaceTransition;
    std::unique_ptr<threading::NativeThreadPool> performanceThreadPool;
    std::unique_ptr<threading::NativeThreadPool> efficiencyThreadPool;

    camera::CameraState cameraState;
    player::PlayerLocomotionState playerLocomotion;
    camera::ViewMode activeViewMode = camera::ViewMode::OrbitalGlobe;

    bool isSimulationPaused = false;
    std::uint32_t pendingSingleStepCount = 0U;
    double pendingRadiativeTimeJumpSeconds = 0.0;
    double microStepAccumulatorSeconds = 0.0;
    double orbitalWarpRateSecondsPerRealSecond = 0.0; // Orbit-only continuous visible warp (0 = live 1x)
    double pendingOrbitalWarpSeconds = 0.0;           // Orbit-only visible playback target (+1d..+1My)
    double pendingContinuousOrbitalWarpSeconds = 0.0; // Continuous share of the pending time, consumed after explicit jumps
    bool isPendingOrbitalWarpGeological = false;      // Preserves geological epoch-quantum mode across boundary-clamped remainders (#97)
    std::uint64_t orbitalMacroEpoch = 0ULL;             // Bumped on orbit-only macro warp to supersede stale surface caches
    std::uint64_t activeSurfaceBufferMacroEpoch = 0ULL; // Macro epoch actually materialized in the active GPU surface buffer (#87)
    simulation::time::SimulationClock elapsedSimulationClock{};
    double elapsedSimulationSeconds = 0.0; // Synchronized scalar mirror of elapsedSimulationClock (#132)
    std::uint64_t completedSimulationSteps = 0ULL;

    double pendingGpuShiftEastMeters = 0.0;
    double pendingGpuShiftNorthMeters = 0.0;
    bool requiresGpuPlanetReset = true;
    bool requiresGpuSurfaceReset = true;
    simulation::time::SimulationClock lastSynchronizedPlanetClock{};
    double lastSyncedPlanetTimeSeconds = 0.0;

    gpu::GpuSurfaceProbeResult latestSurfaceProbeResult;
    std::uint64_t surfaceAnchorGeneration = 1ULL;
    bool pendingCrosshairTeleport = false;
    glm::vec3 pendingTeleportRayOriginMeters{0.0f, 0.0f, 0.0f};
    glm::vec3 pendingTeleportRayDirectionUnit{0.0f, 0.0f, -1.0f};
    std::uint64_t pendingTeleportAnchorGeneration = 0ULL;
    double lastGpuDispatchMilliseconds = 0.0;
};

} // namespace derivean::engine::world
