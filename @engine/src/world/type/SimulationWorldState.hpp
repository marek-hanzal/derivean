#pragma once

#include "camera/type/CameraState.hpp"
#include "planet/type/PlanetConfiguration.hpp"
#include "planet/type/PlanetDiagnostics.hpp"
#include "planet/type/PlanetState.hpp"
#include "sphere/type/VoronoiSphereGrid.hpp"
#include "threading/service/NativeThreadPool.hpp"
#include "time/type/SimulationClock.hpp"
#include "world/time/type/OrbitalTimeJump.hpp"

#include <optional>

#include <cstdint>
#include <memory>

namespace derivean::engine::world {

struct SimulationWorldState {
    simulation::planet::PlanetConfiguration planetConfiguration;
    simulation::sphere::VoronoiSphereGrid planetGrid;
    simulation::planet::PlanetState initialPlanetState;
    simulation::planet::PlanetState currentPlanetState;
    simulation::planet::PlanetDiagnostics latestPlanetDiagnostics;

    std::unique_ptr<threading::NativeThreadPool> performanceThreadPool;
    std::unique_ptr<threading::NativeThreadPool> efficiencyThreadPool;

    camera::CameraState cameraState;

    bool isSimulationPaused = false;
    std::uint32_t pendingSingleStepCount = 0U;
    double pendingRadiativeTimeJumpSeconds = 0.0;
    double microStepAccumulatorSeconds = 0.0;
    std::optional<OrbitalTimeJump> orbitalTimeJump;
    simulation::time::SimulationClock elapsedSimulationClock{};
    double elapsedSimulationSeconds = 0.0; // Synchronized scalar mirror of elapsedSimulationClock (#132)
    std::uint64_t completedSimulationSteps = 0ULL;

    bool requiresGpuPlanetReset = true;
    simulation::time::SimulationClock lastSynchronizedPlanetClock{};
    double lastSyncedPlanetTimeSeconds = 0.0;

};

} // namespace derivean::engine::world
