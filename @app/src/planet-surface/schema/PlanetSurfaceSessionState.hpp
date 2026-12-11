#pragma once

#include "input/schema/DesktopViewport.hpp"
#include "planet-chronology/fn/PlanPlanetAdvance.hpp"
#include "planet-event/schema/PlanetEvent.hpp"
#include "planet-session/schema/GenerationBenchmarkMetrics.hpp"
#include "planet-session/schema/PlanetLaunchMode.hpp"
#include "planet-step/service/PlanetStepWorker.hpp"
#include "planet-surface-input/schema/PlanetSurfaceInput.hpp"
#include "planet-surface-map/schema/PlanetSurfaceMap.hpp"
#include "planet-surface-navigation/schema/SurfaceNavigation.hpp"
#include "planet-surface-teleport/service/SurfaceTeleport.hpp"
#include "planet-surface/service/PlanetSurfaceRenderer.hpp"
#include "planet/schema/PlanetState.hpp"
#include "simulation-tick/schema/SimulationTimeline.hpp"
#include "surface-chunk-stream/schema/SurfaceChunkStream.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-motion/schema/SurfaceMotionDraft.hpp"
#include "surface-player-collision/service/SurfacePlayerCollision.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"
#include "time/schema/SimulationClock.hpp"
#include "ui/service/DiagnosticHud.hpp"

#include <SDL3/SDL.h>
#include <chrono>
#include <cstdint>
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
    engine::surfaceExplorer::SurfacePlayerCollision* collision = nullptr;
    PlanetStepWorker* planetWorker = nullptr;

    engine::surfaceExplorer::SurfaceExplorer explorer{};
    engine::surfaceExplorer::SurfaceChunkStream stream{};
    PlanetSurfaceInput controls{};
    SurfaceNavigation navigation{};
    engine::surfaceExplorer::SurfaceRelief terrain{};

    std::uint64_t worldRunIdentifier = 1U;
    std::uint64_t snapshotRevision = 1U;
    simulation::planet::PlanetState planetState{};
    std::uint64_t nextSurfaceMapRevision = 1U;
    render::world::PlanetSurfaceMap surfaceMap{};
    std::vector<engine::planetEvent::PlanetEvent> planetEvents{};

    engine::SimulationTimeline timeline{};
    engine::surfaceExplorer::SurfaceMotionTimeline motion{};
    std::optional<PlanetStepResult> pendingPublication;
    engine::surfaceExplorer::SurfaceExplorer pendingExplorer{};
    std::optional<engine::surfaceExplorer::SurfaceMotionDraft> pendingMotion;
    std::uint64_t liveOriginNanoseconds = 0;
    std::uint64_t liveTicksIssued = 0;
    simulation::time::SimulationClock liveOriginClock{};
    GenerationBenchmarkMetrics benchmark{};
    std::optional<std::chrono::steady_clock::time_point> activeGenerationStepStart{};

    bool hasLanded = false;
    bool runningClock = false;
    bool computing = false;
    bool failed = false;
    bool advancing = false;
};

} // namespace derivean::application
