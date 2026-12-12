#include "planet-surface/fn/AdvancePlanetSurfaceTimeline.hpp"

#include "orbit/time/constant/DesktopTimeJumpPresets.hpp"
#include "planet-chronology/fn/PlanPlanetAdvance.hpp"
#include "planet-session/fn/PlanetSessionTransitions.hpp"
#include "planet-surface-input/fn/PlayerClock.hpp"
#include "planet-surface-map/fn/BuildPlanetSurfaceMap.hpp"
#include "planet-surface/fn/CompletePlanetTick.hpp"
#include "planet-view/fn/PlanetView.hpp"
#include "planet/fn/PlanetState.hpp"
#include "simulation-tick/fn/SimulationTick.hpp"
#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"
#include "time/fn/SimulationClockOperations.hpp"

#include <algorithm>
#include <cstdio>
#include <exception>
#include <utility>

namespace derivean::application {

namespace {

using namespace simulation::time;
using namespace simulation::chronology;
using TimeAction = orbit::DesktopTimeControl::Action;
// Only the desktop pacer reads wall time. Both rates have integral nanosecond
// periods. A stalled frame leaves unsent pulses due on subsequent calls.
constexpr std::uint64_t livePlanetTickNanoseconds = SDL_NS_PER_SECOND / 128;
constexpr std::uint64_t generationTickNanoseconds = SDL_NS_PER_SECOND / 4;

void startLiveSource(PlanetSurfaceSessionState& session) {
    const auto now = SDL_GetTicksNS();
    if (!session.runningClock) {
        session.liveOriginNanoseconds = now;
        session.liveTicksIssued = 0;
        session.runningClock = true;
    }
    // Landing may start the player while the planet is already running.
    startPlayerClock(session, now);
}

void pauseSources(PlanetSurfaceSessionState& session) {
    session.queuedJump.reset();
    // No subsequent pulse has been admitted, even if its computation is ready.
    if (session.computing) {
        session.planetWorker->finishAdmittedOnly();
    }
    session.runningClock = false;
    pausePlayerClock(session, SDL_GetTicksNS());
}

bool beginPlanetTick(PlanetSurfaceSessionState& session, const SimulationClock& target, double intervalSeconds,
                     std::size_t tickCount) try {
    if (!engine::acceptSimulationTick(session.timeline, target)) {
        return false;
    }
    session.computing = true;
    session.failed = false;
    if (!isPlanetGenerationComplete(session.timeline.confirmedClock)) {
        session.activeGenerationStepStart = std::chrono::steady_clock::now();
    }
    session.planetWorker->request({session.planetState, target, intervalSeconds, tickCount});
    return true;
} catch (const std::exception& failure) {
    std::fprintf(stderr, "[surface] Tick admission failed: %s\n", failure.what());
    rejectPlanetTick(session);
    return false;
}

} // namespace

const char* requestPlanetAdvance(PlanetSurfaceSessionState& session, double durationSeconds) {
    if (isPlanetGenerationComplete(session.timeline.confirmedClock) && durationSeconds > maximumLiveAdvanceSeconds) {
        return "Live fast-forward is limited to one Julian year per request.";
    }
    const auto next = planPlanetAdvance(session.timeline.confirmedClock, durationSeconds);
    if (!next) {
        return "The requested duration cannot advance this clock.";
    }
    if (engine::hasUnfinishedTick(session.timeline)) {
        if (session.runningClock && !session.advancing) {
            pauseSources(session);
            return "Live time paused. A tick is finishing. Wait for ready and retry game_step.";
        }
        return "A step is already computing. Poll game_get_state.";
    }
    if (!beginPlanetTick(session, *next, durationSeconds, 1)) {
        return "Could not admit the requested simulation tick.";
    }
    session.runningClock = false;
    pausePlayerClock(session, SDL_GetTicksNS());
    session.advancing = true;
    return nullptr;
}

void startPlayerGenerationSession(PlanetSurfaceSessionState& session, bool advance) {
    setPlanetLayer(session, engine::camera::OrbitalDiagnosticOverlayMode::NaturalSurface);
    preparePlayerGenerationGlobe(session.window, session.viewport, *session.inspector, session.navigation,
                                 session.controls, *session.teleport, session.explorer,
                                 session.planetState.astronomy.moon, session.planetState.grid->planetRadiusMeters,
                                 session.hasLanded);
    if (advance) {
        static_cast<void>(requestPlanetAdvance(session, planetGenerationEnd.epochSeconds));
    }
}

bool resetPlanetToOrigin(PlanetSurfaceSessionState& session, simulation::planet::PlanetConfiguration configuration,
                         bool resumeGeneration) try {
    auto initial = simulation::planet::initializePlanet(configuration);
    if (!initial) {
        return false;
    }
    auto map = render::world::buildPlanetSurfaceMap(
        initial->grid, session.nextSurfaceMapRevision, session.worldRunIdentifier + 1U, session.snapshotRevision + 1U,
        initial->incidentSolarIrradianceWattsPerSquareMeter, &initial->materials->magmaOcean);
    auto relief = engine::surfaceExplorer::buildPlanetarySurfaceRelief(initial->grid);
    using engine::surfaceExplorer::SurfaceRelief;
    auto terrain = std::make_shared<const SurfaceRelief>(
        SurfaceRelief{.planetaryCells = std::move(relief), .revision = session.terrain->revision + 1});
    session.planetWorker->discardPending();
    session.terrain = std::move(terrain);
    session.stream = {};
    session.surfaceMap = std::move(map);
    ++session.nextSurfaceMapRevision;
    // The local chart is in metres. Preserve its angular offset from
    // the anchor when a new volatile inventory changes the planet radius.
    // Altitude is already measured above the local ground in metres.
    const double previousRadius = session.planetState.grid->planetRadiusMeters;
    if (initial->grid->planetRadiusMeters != previousRadius) {
        session.explorer.chartMeters *= initial->grid->planetRadiusMeters / previousRadius;
    }
    session.planetState = std::move(*initial);
    if (session.inspector) {
        session.inspector->publishPlanetSize(session.planetState.grid->planetRadiusMeters);
    }
    session.teleport->cancel();
    session.benchmark = {};
    session.activeGenerationStepStart.reset();
    session.navigation.pickedSurfaceDirection.reset();
    session.navigation.lastClickPositionPixels.reset();
    session.navigation.landingConfirmedByAction = false;
    ++session.worldRunIdentifier;
    ++session.snapshotRevision;
    session.timeline = {};
    session.queuedJump.reset();
    resetPlayerClock(session);
    session.controls.heldKeys.reset();
    session.controls.jump = false;
    if (session.navigation.opened) {
        keepGlobeCameraOutsideMoon(session.navigation.camera, session.planetState.astronomy.moon,
                                   session.planetState.grid->planetRadiusMeters);
    }
    session.runningClock = session.computing = session.failed = session.advancing = false;
    if (session.launchMode == PlanetLaunchMode::Player && session.window) {
        startPlayerGenerationSession(session, resumeGeneration);
    }
    return true;
} catch (const std::exception& failure) {
    std::fprintf(stderr, "[planet] Initialization failed: %s\n", failure.what());
    return false;
}

void applyPlanetTimeControl(PlanetSurfaceSessionState& session, const orbit::DesktopTimeControl& timeControl) {
    switch (timeControl.action) {
    case TimeAction::Reset:
        static_cast<void>(resetPlanetToOrigin(session, session.planetState.configuration, true));
        break;
    case TimeAction::SolarDay:
    case TimeAction::Jump:
        if (session.computing && !session.advancing) {
            // A desktop click can race an automatic tick. Let only the
            // admitted tick finish before interpreting the jump from there.
            pauseSources(session);
            if (isPlanetGenerationComplete(session.timeline.confirmedClock) ==
                isPlanetGenerationComplete(session.timeline.targetClock)) {
                session.queuedJump = timeControl;
            }
        } else {
            const double seconds = timeControl.action == TimeAction::SolarDay
                                       ? session.planetState.astronomy.planet.solarDaySeconds
                                       : timeControl.durationSeconds;
            if (const char* error = requestPlanetAdvance(session, seconds)) {
                std::fprintf(stderr, "[surface] Jump rejected: %s\n", error);
            }
        }
        break;
    case TimeAction::Live:
        session.queuedJump.reset();
        startLiveSource(session);
        break;
    case TimeAction::Pause:
    case TimeAction::Stop:
        pauseSources(session);
        break;
    }
}

void pollPlanetStep(PlanetSurfaceSessionState& session) {
    if (session.computing) {
        completePlanetTick(session);
        if (!session.computing && session.queuedJump) {
            const auto jump = *std::exchange(session.queuedJump, std::nullopt);
            if (!session.failed) {
                applyPlanetTimeControl(session, jump);
            }
        }
    }
}

void advanceLivePlanetClock(PlanetSurfaceSessionState& session, std::uint64_t nowNanoseconds) {
    if (!session.runningClock || nowNanoseconds < session.liveOriginNanoseconds ||
        engine::hasUnfinishedTick(session.timeline)) {
        return;
    }
    const auto period = isPlanetGenerationComplete(session.timeline.confirmedClock) ? livePlanetTickNanoseconds
                                                                                    : generationTickNanoseconds;
    const auto dueTicks = (nowNanoseconds - session.liveOriginNanoseconds) / period;
    if (dueTicks <= session.liveTicksIssued) {
        return;
    }
    constexpr std::uint64_t maximumAdmissionsPerWake = 16;
    const auto tickCount = std::min(maximumAdmissionsPerWake, dueTicks - session.liveTicksIssued);
    const double seconds = static_cast<double>(period) / static_cast<double>(SDL_NS_PER_SECOND);
    const auto next = planPlanetAdvance(session.timeline.confirmedClock, seconds);
    if (!next || !beginPlanetTick(session, *next, seconds, tickCount)) {
        session.runningClock = false;
        pausePlayerClock(session, SDL_GetTicksNS());
        return;
    }
    ++session.liveTicksIssued;
}

} // namespace derivean::application
