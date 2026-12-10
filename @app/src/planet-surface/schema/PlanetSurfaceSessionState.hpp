#pragma once

#include "astronomy/schema/PlanetSkyAstronomyState.hpp"
#include "astronomy/type/PlanetaryOrbitConfiguration.hpp"
#include "input/type/DesktopViewport.hpp"
#include "planet-conservation/schema/PlanetConservationLedger.hpp"
#include "planet-event/schema/PlanetEvent.hpp"
#include "planet-session/schema/GenerationBenchmarkMetrics.hpp"
#include "planet-session/schema/PlanetLaunchMode.hpp"
#include "planet-surface-clock/service/SurfaceCoolingWorker.hpp"
#include "planet-surface-input/schema/PlanetSurfaceInput.hpp"
#include "planet-surface-map/schema/PlanetSurfaceMap.hpp"
#include "planet-surface-navigation/schema/SurfaceNavigation.hpp"
#include "planet-surface-teleport/service/SurfaceTeleport.hpp"
#include "planet-surface/service/PlanetSurfaceRenderer.hpp"
#include "post-impact-initial-state/constant/PostImpactReference.hpp"
#include "post-impact-melt-cooling/schema/PostImpactMeltCoolingPlan.hpp"
#include "post-impact-planet/schema/PostImpactPlanetCooling.hpp"
#include "secular-thermal/schema/SecularThermalPlanetState.hpp"
#include "surface-chunk-stream/schema/SurfaceChunkStream.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-player-collision/service/SurfacePlayerCollision.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"
#include "time/type/SimulationClock.hpp"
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
    bool automatedPlayerMcp = false;
    input::DesktopViewport viewport{};

    render::world::PlanetSurfaceRenderer* renderer = nullptr;
    ui::DiagnosticHud* inspector = nullptr;
    SurfaceTeleport* teleport = nullptr;
    engine::surfaceExplorer::SurfacePlayerCollision* collision = nullptr;
    SurfaceCoolingWorker* coolingWorker = nullptr;

    engine::surfaceExplorer::SurfaceExplorer explorer{};
    engine::surfaceExplorer::SurfaceChunkStream stream{};
    PlanetSurfaceInput controls{};
    SurfaceNavigation navigation{};
    engine::surfaceExplorer::SurfaceRelief terrain{};

    std::uint64_t worldRunIdentifier = 1U;
    std::uint64_t snapshotRevision = 1U;
    std::uint64_t activeImpactSeed = simulation::postImpact::referenceImpactThermalSeed;
    simulation::postImpact::PostImpactPlanetCooling initialPlanet{};
    simulation::postImpact::PostImpactPlanetCooling coolingReadings{};
    simulation::planetConservation::PlanetConservationLedger conservationLedger{};
    simulation::secularThermal::SecularThermalPlanetState secularThermalState{};
    std::uint64_t nextSurfaceMapRevision = 1U;
    render::world::PlanetSurfaceMap surfaceMap{};
    std::vector<engine::planetEvent::PlanetEvent> planetEvents{};

    simulation::time::SimulationClock confirmedClock{};
    simulation::time::SimulationClock targetClock{};
    simulation::time::SimulationClock requestedClock{};
    simulation::time::SimulationClock astronomyClock{};
    simulation::astronomy::PlanetaryOrbitConfiguration orbitConfiguration{};
    simulation::astronomy::PlanetSkyAstronomyState astronomy{};

    GenerationBenchmarkMetrics benchmark{};
    std::optional<std::chrono::steady_clock::time_point> activeGenerationStepStart{};
    std::optional<simulation::postImpact::PostImpactMeltCoolingPlan> meltCoolingPlan{};

    bool hasLanded = false;
    bool runningClock = false;
    bool computing = false;
    bool failed = false;
    bool advancing = false;
};

} // namespace derivean::application
