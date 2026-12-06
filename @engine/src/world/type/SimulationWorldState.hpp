#pragma once

#include "camera/type/CameraState.hpp"
#include "camera/type/ViewMode.hpp"
#include "gpu/type/GpuSurfaceProbeResult.hpp"
#include "planet/type/PlanetConfiguration.hpp"
#include "planet/type/PlanetDiagnostics.hpp"
#include "planet/type/PlanetState.hpp"
#include "sphere/type/VoronoiSphereGrid.hpp"
#include "threading/service/NativeThreadPool.hpp"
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
    camera::ViewMode activeViewMode = camera::ViewMode::OrbitalGlobe;

    bool isSimulationPaused = false;
    std::uint32_t pendingSingleStepCount = 0U;
    double pendingRadiativeTimeJumpSeconds = 0.0;
    double elapsedSimulationSeconds = 0.0;
    std::uint64_t completedSimulationSteps = 0ULL;

    double pendingGpuShiftEastMeters = 0.0;
    double pendingGpuShiftNorthMeters = 0.0;
    bool requiresGpuPlanetReset = true;
    bool requiresGpuSurfaceReset = true;
    double lastSyncedPlanetTimeSeconds = 0.0;

    gpu::GpuSurfaceProbeResult latestSurfaceProbeResult;
    double lastGpuDispatchMilliseconds = 0.0;
};

} // namespace derivean::engine::world
