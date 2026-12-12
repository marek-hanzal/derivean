// 281 lines. The shared session fixture checks publication, rollback and player independence
// across both ticking modes in the same window and worker lifecycle.
#include "GpuContractTests.hpp"
#include "PlanetTickCollisionChecks.hpp"
#include "planet-surface-input/fn/QueuePlanetSurfaceMotion.hpp"
#include "planet-surface-map/fn/BuildPlanetSurfaceMap.hpp"
#include "planet-surface/fn/AdvancePlanetSurfaceTimeline.hpp"
#include "planet-surface/fn/CompletePlanetTick.hpp"
#include "planet/fn/PlanetState.hpp"
#include "simulation-tick/fn/SimulationTick.hpp"

#include <cstdio>
#include <memory>
#include <utility>

namespace derivean::application::test {
namespace {
using namespace engine::surfaceExplorer;
using namespace simulation::time;
using namespace simulation::planet;
using Action = orbit::DesktopTimeControl::Action;

bool verifyIndependentPlayer() {
    PlanetStepWorker worker;
    PlayerMotionWorker playerWorker;
    PlanetSurfaceSessionState session;
    session.planetWorker = &worker;
    session.playerWorker = &playerWorker;
    session.launchMode = PlanetLaunchMode::GenerationInspector;
    session.planetState =
        initializePlanet({.subdivisionLevel = simulation::sphere::standardPlanetarySubdivisionLevel}).value();
    const auto initialMaterials = session.planetState.materials;
    if (!initialMaterials) {
        return false;
    }
    session.navigation.mapMode = engine::camera::OrbitalDiagnosticOverlayMode::MagmaTemperature;
    session.surfaceMap = render::world::buildPlanetSurfaceMap(
        session.planetState.grid, session.nextSurfaceMapRevision++, session.worldRunIdentifier,
        session.snapshotRevision, session.planetState.incidentSolarIrradianceWattsPerSquareMeter,
        &initialMaterials->magmaOcean);
    const auto initialFlux = session.surfaceMap.convectiveFlux.values;
    const auto initialVisualRevision = session.surfaceMap.visualRevision;
    session.hasLanded = true;
    session.controls.lookCaptured = true;
    applyPlanetTimeControl(session, {Action::Live});
    const auto start = session.liveOriginNanoseconds;
    constexpr auto quarter = SDL_NS_PER_SECOND / 4;
    advanceLivePlanetClock(session, start + quarter - 1);
    if (session.timeline.acceptedTicks != 0) {
        return false;
    }
    advanceLivePlanetClock(session, start + quarter);
    // Withhold publication for several frames. Even an already finished
    // worker must never change the visible planet by itself.
    const auto initial = session.explorer;
    session.controls.heldKeys.set(SDL_SCANCODE_W);
    auto pose = initial;
    pose.yawRadians += 0.25;
    // A turn arrives while the player worker is also busy. The camera must
    // show it immediately and the late command must survive the handoff.
    advancePlayerClock(session, start + quarter);
    queuePlanetSurfaceMotion(session, start + quarter - 1, pose);
    if (!playerWorker.pending() || surfaceCameraPose(session).yawRadians != pose.yawRadians ||
        session.explorer.yawRadians != initial.yawRadians || !collectPlayerStep(session)) {
        return false;
    }
    for (unsigned index = 1; index <= 6; ++index) {
        if (!runPlayerStep(session, start + quarter + index * SDL_NS_PER_SECOND / 128)) {
            return false;
        }
    }
    if (!session.computing || session.timeline.acceptedTicks != 1 || session.timeline.completedTicks != 0 ||
        session.snapshotRevision != 1 || session.explorer.yawRadians != pose.yawRadians ||
        session.explorer.chartMeters == initial.chartMeters) {
        return false;
    }
    const auto beforeCommit = session.explorer;
    if (!drainPlanet(session) || session.timeline.completedTicks != 1 || session.snapshotRevision != 2 ||
        !areSimulationClocksEqual(session.timeline.confirmedClock, {0.25}) ||
        session.explorer.chartMeters != beforeCommit.chartMeters ||
        session.surfaceMap.solarIrradiance.values != session.planetState.incidentSolarIrradianceWattsPerSquareMeter ||
        !session.planetState.incidentSolarEnergy || session.surfaceMap.solarEnergy.durationSeconds != 0.25 ||
        session.surfaceMap.solarEnergy.values != session.planetState.incidentSolarEnergy->joulesPerSquareMeter ||
        !(session.surfaceMap.mantleSpeed.maximum > 0.0)) {
        return false;
    }
    // Seal a partial player interval, then wait with a key held. Resume at
    // exactly that position after jumping beyond the solar energy interval.
    session.runningClock = false;
    pausePlayerClock(session, start + 301'000'000);
    if (!runPlayerStep(session, start + SDL_NS_PER_SECOND)) {
        return false;
    }
    if (!playerStopped(session)) {
        return false;
    }
    const auto stopped = session.explorer;
    const auto stoppedAt = session.motion.confirmed;
    const auto jumpSeconds = session.planetState.astronomy.planet.solarDaySeconds + 1.0;
    if (requestPlanetAdvance(session, jumpSeconds) || !drainPlanet(session) ||
        session.planetState.incidentSolarEnergy || session.planetState.materials == initialMaterials ||
        session.surfaceMap.visualRevision == initialVisualRevision ||
        session.surfaceMap.convectiveFlux.values == initialFlux || !session.surfaceMap.solarEnergy.values.empty() ||
        !session.surfaceMap.solarEnergy.colors.empty()) {
        return false;
    }
    const auto& columns = session.planetState.materials->magmaOcean.cells;
    for (std::size_t index = 0; index < columns.size(); ++index) {
        const auto& column = columns[index];
        if (session.surfaceMap.magmaTemperature.values[index] != column.potentialTemperatureKelvin ||
            session.surfaceMap.magmaBuoyancy.values[index] != column.upperLayerBuoyancyMetersPerSecondSquared ||
            session.surfaceMap.convectiveFlux.values[index] != column.peakConvectiveFluxWattsPerSquareMeter ||
            session.surfaceMap.mantleSpeed.values[index] != column.peakSpeedMetersPerSecond ||
            session.surfaceMap.meltFraction.values[index] != column.meltFraction) {
            return false;
        }
    }
    session.controls.heldKeys.reset();
    pose.yawRadians += 0.75;
    queuePlanetSurfaceMotion(session, start + 2 * SDL_NS_PER_SECOND, pose);
    if (!runPlayerStep(session, start + 30 * SDL_NS_PER_SECOND)) {
        return false;
    }
    startPlayerClock(session, start + 60 * SDL_NS_PER_SECOND);
    if (!runPlayerStep(session, start + 60 * SDL_NS_PER_SECOND)) {
        return false;
    }
    return session.explorer.chartMeters == stopped.chartMeters && session.explorer.yawRadians == stopped.yawRadians &&
           areSimulationClocksEqual(session.motion.confirmed, stoppedAt) && session.motion.held.forward == 0.0 &&
           session.timeline.completedTicks == 2;
}

bool verifyPlanetPacingAndRollback() {
    PlanetStepWorker worker;
    PlayerMotionWorker playerWorker;
    SurfaceTeleport teleport;
    PlanetSurfaceSessionState session;
    session.planetWorker = &worker;
    session.playerWorker = &playerWorker;
    session.teleport = &teleport;
    const auto origin = simulation::chronology::planetGenerationEnd;
    session.timeline.confirmedClock = session.timeline.targetClock = origin;
    // Exercise live pacing at the split clock boundary. Start the physical fixture
    // one generation tick earlier and compute its actual sky and map inputs at origin.
    auto before = initializePlanet({.subdivisionLevel = simulation::sphere::standardPlanetarySubdivisionLevel}).value();
    before.clock = advanceSimulationClock(origin, -0.25);
    auto materials = std::make_shared<PlanetMaterials>(*before.materials);
    materials->mixingClock = before.clock;
    before.materials = std::move(materials);
    session.planetState = advancePlanet(before, origin).value();
    // A settled material clock permits a full speculative batch. Isolate
    // pacing here by giving the fixture a zero turnover rate.
    auto settled = std::make_shared<PlanetMaterials>(*session.planetState.materials);
    settled->magmaOcean.maximumNormalizedMixingRatePerSecond = 0;
    session.planetState.materials = std::move(settled);
    applyPlanetTimeControl(session, {Action::Live});
    constexpr auto period = SDL_NS_PER_SECOND / 128;
    const auto now = session.liveOriginNanoseconds + 20 * period;
    advanceLivePlanetClock(session, now);
    if (!session.computing || session.timeline.acceptedTicks != 1 || !drainPlanet(session) ||
        session.timeline.completedTicks != 16) {
        return false;
    }
    advanceLivePlanetClock(session, now);
    applyPlanetTimeControl(session, {Action::Pause});
    applyPlanetTimeControl(session, {Action::Live});
    if (!drainPlanet(session) || session.timeline.completedTicks != 17 ||
        !areSimulationClocksEqual(session.timeline.confirmedClock, advanceSimulationClock(origin, 17.0 / 128))) {
        return false;
    }
    const auto previous = session.planetState.clock;
    if (requestPlanetAdvance(session, 1.0)) {
        return false;
    }
    // Reject a result whose world identity no longer matches the reservation.
    ++session.planetState.configuration.seed;
    if (drainPlanet(session) || worker.pendingStepProgressFraction() || !session.failed ||
        session.timeline.completedTicks != 17 || session.timeline.acceptedTicks != 17 ||
        session.snapshotRevision != 18 || !areSimulationClocksEqual(session.timeline.targetClock, previous) ||
        !areSimulationClocksEqual(session.planetState.clock, previous)) {
        return false;
    }
    session.hasLanded = true;
    startPlayerClock(session, now);
    advancePlayerClock(session, now + period);
    if (!playerWorker.pending() || requestPlanetAdvance(session, 1.0) ||
        !resetPlanetToOrigin(session, session.planetState.configuration, false) ||
        worker.pendingStepProgressFraction() || requestPlanetAdvance(session, 2.0) || !drainPlanet(session) ||
        !collectPlayerStep(session) || !playerStopped(session)) {
        return false;
    }
    if (session.timeline.completedTicks != 1 || session.worldRunIdentifier != 2 ||
        session.surfaceMap.grid != session.planetState.grid || !surfaceObserverMatchesGrid(session) ||
        session.surfaceMap.magmaTemperature.values.size() != session.planetState.grid->totalCellCount ||
        session.surfaceMap.magmaBuoyancy.values.size() != session.planetState.grid->totalCellCount ||
        session.surfaceMap.mantleSpeed.values.size() != session.planetState.grid->totalCellCount ||
        !(session.surfaceMap.mantleSpeed.maximum > 0.0) ||
        session.surfaceMap.meltFraction.values.size() != session.planetState.grid->totalCellCount ||
        !areSimulationClocksEqual(session.planetState.clock, {2.0})) {
        return false;
    }
    applyPlanetTimeControl(session, {Action::Live});
    advanceLivePlanetClock(session, session.liveOriginNanoseconds + SDL_NS_PER_SECOND);
    // A hot mantle returns immediately after one solve even with four pulses due.
    if (!drainPlanet(session) || session.timeline.completedTicks != 2 ||
        !areSimulationClocksEqual(session.planetState.clock, {2.25})) {
        return false;
    }
    advanceLivePlanetClock(session, session.liveOriginNanoseconds + SDL_NS_PER_SECOND);
    if (!requestPlanetAdvance(session, 3.0) || session.runningClock || !drainPlanet(session) ||
        session.timeline.completedTicks != 3 || !areSimulationClocksEqual(session.planetState.clock, {2.5})) {
        return false;
    }
    applyPlanetTimeControl(session, {Action::Live});
    advanceLivePlanetClock(session, session.liveOriginNanoseconds + SDL_NS_PER_SECOND);
    applyPlanetTimeControl(session, {Action::Jump, 3.0});
    return !session.runningClock && drainPlanet(session) && session.timeline.completedTicks == 5 &&
           areSimulationClocksEqual(session.planetState.clock, {5.75});
}

bool verifyLiveSource(int frequency, SurfaceExplorer& explorer) {
    PlanetSurfaceSessionState session;
    PlayerMotionWorker playerWorker;
    session.playerWorker = &playerWorker;
    session.planetState.grid = playerTestGrid();
    session.hasLanded = true;
    session.controls.lookCaptured = true;
    applyPlanetTimeControl(session, {orbit::DesktopTimeControl::Action::Live});
    const auto start = session.liveOriginNanoseconds;
    ui::DiagnosticHud inspector;
    const auto key = [&](SDL_EventType type, std::uint64_t elapsedNanoseconds) {
        SDL_Event event{};
        event.key.type = type;
        event.key.timestamp = start + elapsedNanoseconds;
        event.key.scancode = SDL_SCANCODE_W;
        event.key.key = SDLK_W;
        auto pose = requestedSurfacePose(session);
        static_cast<void>(handlePlanetSurfaceInput(event, nullptr, inspector, pose, session.controls));
        queuePlanetSurfaceMotion(session, event, pose);
    };
    bool pressed = false;
    bool released = false;
    for (int frame = 1; frame <= frequency; ++frame) {
        const auto elapsed = static_cast<std::uint64_t>(frame) * SDL_NS_PER_SECOND / frequency;
        if (elapsed > 200'000'000 && elapsed < 700'000'000) {
            continue;
        }
        if (!pressed && elapsed >= 213'000'000) {
            key(SDL_EVENT_KEY_DOWN, 213'000'000);
            pressed = true;
        }
        if (!released && elapsed >= 617'000'000) {
            key(SDL_EVENT_KEY_UP, 617'000'000);
            released = true;
        }
        if (!runPlayerStep(session, start + elapsed)) {
            return false;
        }
    }
    if (!runPlayerStep(session, start + SDL_NS_PER_SECOND)) {
        return false;
    }
    explorer = session.explorer;
    return session.timeline.completedTicks == 0 && glm::length(explorer.chartMeters) > 1.0;
}
} // namespace

bool verifyPlanetTicks() {
    SurfaceExplorer slow, regular, fast;
    const bool independent = verifyIndependentPlayer();
    const bool atomic = verifyPlanetPacingAndRollback() && verifyResetLocation();
    const bool gravity = verifySurfaceFreeFall();
    const bool replay = verifyLiveSource(30, slow) && verifyLiveSource(60, regular) && verifyLiveSource(144, fast) &&
                        slow.chartMeters == regular.chartMeters && slow.chartMeters == fast.chartMeters;
    const bool stationary =
        verifyJumpPreservesPlayer(false) && verifyJumpPreservesPlayer(true) && verifyPlacementDuringMotion();
    std::printf("[planet-ticks] independent %d, atomic %d, gravity %d, replay %d, jump preserves player %d\n",
                independent, atomic, gravity, replay, stationary);
    return independent && atomic && gravity && replay && stationary;
}
} // namespace derivean::application::test
