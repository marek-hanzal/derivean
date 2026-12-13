#pragma once

#include "PlanetTickTestSteps.hpp"
#include "planet-chronology/fn/PlanPlanetAdvance.hpp"
#include "planet-surface/fn/CompletePlanetTick.hpp"
#include "planet-surface/fn/ProcessPlanetSurfaceEvents.hpp"
#include "planet/fn/PlanetState.hpp"

namespace derivean::application::test {

inline bool verifyPausedGeneration(ui::DiagnosticHud& inspector, const input::DesktopViewport& viewport,
                                   float horizontalPixels, float verticalPixels) {
    PlanetStepWorker worker;
    PlayerMotionWorker player;
    SurfaceTeleport teleport;
    PlanetSurfaceSessionState session;
    session.planetWorker = &worker;
    session.playerWorker = &player;
    session.teleport = &teleport;
    session.inspector = &inspector;
    session.viewport = viewport;
    session.navigation.opened = true;
    session.planetState = simulation::planet::initializePlanet().value();
    prepareTickMap(session);
    constexpr double elapsedSeconds = 0.125;
    if (requestPlanetAdvance(session, elapsedSeconds) || !drainPlanet(session)) {
        return false;
    }
    const auto materials = session.planetState.materials;
    input::DesktopEventQueue events;
    SDL_Event click{};
    click.button = {
        .type = SDL_EVENT_MOUSE_BUTTON_DOWN, .button = SDL_BUTTON_LEFT, .x = horizontalPixels, .y = verticalPixels};
    if (!SDL_PushEvent(&click)) {
        return false;
    }
    click.button.type = SDL_EVENT_MOUSE_BUTTON_UP;
    if (!SDL_PushEvent(&click)) {
        return false;
    }
    processPlanetSurfaceEvents(session, events);
    const bool resumed =
        session.worldRunIdentifier == 1 && session.snapshotRevision == 2 && session.timeline.completedTicks == 1 &&
        session.planetState.materials == materials &&
        simulation::time::areSimulationClocksEqual(session.timeline.confirmedClock, {elapsedSeconds}) &&
        session.advancing &&
        simulation::time::areSimulationClocksEqual(session.timeline.targetClock,
                                                   simulation::chronology::planetGenerationEnd);
    if (!resumed) {
        std::fprintf(stderr,
                     "[generation-lifecycle] Resume at 0.125 s expected run 1 revision 2 ticks 1 advancing 1, "
                     "got run %llu revision %llu ticks %llu advancing %d\n",
                     static_cast<unsigned long long>(session.worldRunIdentifier),
                     static_cast<unsigned long long>(session.snapshotRevision),
                     static_cast<unsigned long long>(session.timeline.completedTicks), session.advancing);
    }
    // Only check admission here. The full history belongs in the standalone replay.
    if (session.computing) {
        rejectPlanetTick(session);
    }
    return resumed;
}

} // namespace derivean::application::test
