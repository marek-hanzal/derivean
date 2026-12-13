#pragma once

#include "input/schema/DesktopViewport.hpp"
#include "orbit/time/schema/DesktopTimeControl.hpp"
#include "planet-checkpoint/schema/CheckpointWrite.hpp"
#include "planet-chronology/fn/PlanPlanetAdvance.hpp"
#include "planet-event/schema/PlanetEvent.hpp"
#include "planet-session/schema/GenerationBenchmarkMetrics.hpp"
#include "planet-session/schema/PlanetLaunchMode.hpp"
#include "planet-step/service/PlanetStepWorker.hpp"
#include "planet-surface-input/schema/PlanetSurfaceInput.hpp"
#include "planet-surface-input/schema/PlayerTerrainInterval.hpp"
#include "planet-surface-input/service/PlayerMotionWorker.hpp"
#include "planet-surface-map/schema/PlanetSurfaceMap.hpp"
#include "planet-surface-navigation/schema/SurfaceNavigation.hpp"
#include "planet-surface-teleport/service/SurfaceTeleport.hpp"
#include "planet-surface/service/PlanetSurfaceRenderer.hpp"
#include "planet/schema/PlanetState.hpp"
#include "simulation-tick/schema/SimulationTimeline.hpp"
#include "surface-chunk-stream/schema/SurfaceChunkStream.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-motion/schema/SurfaceMotionTimeline.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"
#include "time/schema/SimulationClock.hpp"
#include "ui/service/DiagnosticHud.hpp"

#include <SDL3/SDL.h>
#include <chrono>
#include <cstdint>
#include <memory>
#include <optional>
#include <vector>

namespace derivean::application {

// Explicit runtime state and non-owning subsystem handles for one active desktop planet session.
struct PlanetSurfaceSessionState {
    SDL_Window* window = nullptr;
    PlanetLaunchMode launchMode = PlanetLaunchMode::Player;
    input::DesktopViewport viewport{};

    render::world::PlanetSurfaceRenderer* renderer = nullptr;
    ui::DiagnosticHud* inspector = nullptr;
    SurfaceTeleport* teleport = nullptr;
    PlayerMotionWorker* playerWorker = nullptr;
    PlanetStepWorker* planetWorker = nullptr;

    engine::surfaceExplorer::SurfaceExplorer explorer{};
    engine::surfaceExplorer::SurfaceChunkStream stream{};
    PlanetSurfaceInput controls{};
    SurfaceNavigation navigation{};
    std::shared_ptr<const engine::surfaceExplorer::SurfaceRelief> terrain =
        std::make_shared<const engine::surfaceExplorer::SurfaceRelief>();

    std::uint64_t worldRunIdentifier = 1U;
    std::uint64_t snapshotRevision = 1U;
    simulation::planet::PlanetState planetState{};
    CheckpointWrite checkpoint{};
    std::uint64_t nextSurfaceMapRevision = 1U;
    render::world::PlanetSurfaceMap surfaceMap{};
    std::vector<engine::planetEvent::PlanetEvent> planetEvents{};

    engine::SimulationTimeline timeline{};
    engine::surfaceExplorer::SurfaceMotionTimeline motion{};
    // While motion lags, explorer is fitted to the visible planet. Resume Jolt from the
    // unprojected pose at motion.confirmed on the first outstanding terrain instead.
    std::vector<PlayerTerrainInterval> playerTerrainHistory{};
    engine::surfaceExplorer::SurfaceExplorer playerBeforeTerrainChanges{};
    std::uint64_t playerPlacementRevision = 0;
    simulation::time::SimulationClock playerTargetClock{};
    bool playerTickPending = false;
    // A single paused control step owns the input queue from reservation through the worker's release.
    bool steppingPlayer = false;
    bool playerMotionFailed = false;
    std::optional<orbit::DesktopTimeControl> queuedJump;
    std::uint64_t liveOriginNanoseconds = 0;
    GenerationBenchmarkMetrics benchmark{};
    std::optional<std::chrono::steady_clock::time_point> activeGenerationStepStart{};

    bool hasLanded = false;
    bool runningClock = false;
    bool computing = false;
    bool failed = false;
    bool advancing = false;
};

} // namespace derivean::application
