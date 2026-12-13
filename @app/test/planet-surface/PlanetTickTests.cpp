#include "GpuContractTests.hpp"
#include "MaterialTickChecks.hpp"
#include "PlanetTickCollisionChecks.hpp"
#include "PlanetTickPacingChecks.hpp"
#include "planet-surface-input/fn/QueuePlanetSurfaceMotion.hpp"
#include "planet-surface-map/fn/BuildPlanetSurfaceMap.hpp"
#include "planet-surface/fn/AdvancePlanetSurfaceTimeline.hpp"
#include "planet-surface/fn/CompletePlanetTick.hpp"
#include "planet-view/fn/PlanetView.hpp"
#include "planet/fn/PlanetState.hpp"
#include "simulation-tick/fn/SimulationTick.hpp"

#include <cstdio>

namespace derivean::application::test {
namespace {
using namespace engine::surfaceExplorer;
using namespace simulation::time;
using namespace simulation::planet;
using Action = orbit::DesktopTimeControl::Action;

bool verifySlowPlanetTick() {
    PlanetStepWorker worker;
    PlayerMotionWorker playerWorker;
    PlanetSurfaceSessionState session;
    session.planetWorker = &worker;
    session.playerWorker = &playerWorker;
    session.launchMode = PlanetLaunchMode::GenerationInspector;
    session.planetState = initializePlanet().value();
    const auto initialMaterials = session.planetState.materials;
    if (!initialMaterials) {
        return false;
    }
    session.navigation.mapMode = engine::camera::OrbitalDiagnosticOverlayMode::CellVolume;
    session.surfaceMap = render::world::buildPlanetSurfaceMap(
        session.planetState.grid, session.nextSurfaceMapRevision++, session.worldRunIdentifier,
        session.snapshotRevision, session.planetState.incidentSolarIrradianceWattsPerSquareMeter, initialMaterials);
    session.hasLanded = true;
    session.controls.lookCaptured = true;
    applyPlanetTimeControl(session, {Action::Live});
    const auto start = session.liveOriginNanoseconds;
    constexpr auto quarter = SDL_NS_PER_SECOND / 4;
    advanceLivePlanetClock(session, start + quarter - 1);
    if (session.timeline.acceptedTicks != 0) {
        return false;
    }
    const auto initial = session.explorer;
    session.controls.heldKeys.set(SDL_SCANCODE_W);
    queuePlanetSurfaceMotion(session, start + quarter / 2, initial);
    advanceLivePlanetClock(session, start + quarter);
    // Withhold publication for ten wall seconds, even if the worker has finished.
    // The camera responds but neither collision nor the player clock can get ahead.
    const auto surfaceVolumes = session.surfaceMap.cellVolume.values;
    using Depth = ui::PlanetGridControlAction::Depth;
    const auto& grid = *session.planetState.grid;
    if (!moveVolumeSlice(session, Depth::Top) ||
        session.surfaceMap.volumeDepthMeters != grid.planetRadiusMeters - grid.outerRadiusMeters ||
        !moveVolumeSlice(session, Depth::Center) || session.surfaceMap.volumeDepthMeters != grid.planetRadiusMeters ||
        !moveVolumeSlice(session, Depth::Surface) || session.surfaceMap.cellVolume.values != surfaceVolumes ||
        !moveVolumeSlice(session, Depth::Outward) || session.surfaceMap.volumeDepthMeters >= 0.0 ||
        !moveVolumeSlice(session, Depth::Surface) || !moveVolumeSlice(session, Depth::Inward) ||
        session.surfaceMap.volumeDepthMeters <= 0.0 || session.surfaceMap.cellVolume.values == surfaceVolumes) {
        return false;
    }
    const auto selectedDepth = session.surfaceMap.volumeDepthMeters;
    const auto selectedVolumes = session.surfaceMap.cellVolume.values;
    const auto selectedRevision = session.surfaceMap.visualRevision;
    const auto late = start + 10 * SDL_NS_PER_SECOND;
    auto pose = initial;
    pose.yawRadians += 0.25;
    queuePlanetSurfaceMotion(session, late, pose);
    advanceLivePlanetClock(session, late);
    advancePlayerClock(session);
    if (!session.computing || session.timeline.acceptedTicks != 1 || session.timeline.completedTicks != 0 ||
        session.snapshotRevision != 1 || playerWorker.pending() ||
        surfaceCameraPose(session).yawRadians != pose.yawRadians ||
        session.explorer.chartMeters != initial.chartMeters ||
        !areSimulationClocksEqual(session.motion.confirmed, {}) ||
        !areSimulationClocksEqual(session.playerTargetClock, {})) {
        return false;
    }
    applyPlanetTimeControl(session, {Action::Pause});
    if (playerStopped(session) || !drainPlanet(session) || session.timeline.completedTicks != 1 ||
        session.snapshotRevision != 2 || !areSimulationClocksEqual(session.timeline.confirmedClock, {0.25}) ||
        !areSimulationClocksEqual(session.playerTargetClock, {0.25}) ||
        !areSimulationClocksEqual(session.motion.confirmed, {}) ||
        session.surfaceMap.solarIrradiance.values != session.planetState.incidentSolarIrradianceWattsPerSquareMeter ||
        !session.planetState.incidentSolarEnergy || session.surfaceMap.solarEnergy.durationSeconds != 0.25 ||
        session.surfaceMap.solarEnergy.values != session.planetState.incidentSolarEnergy->joulesPerSquareMeter ||
        session.surfaceMap.volumeDepthMeters != selectedDepth ||
        session.surfaceMap.cellVolume.values != selectedVolumes) {
        return false;
    }
    if (!runPlayerStep(session) || !playerStopped(session) ||
        !areSimulationClocksEqual(session.motion.confirmed, {0.25}) ||
        session.explorer.chartMeters == initial.chartMeters || session.explorer.yawRadians != pose.yawRadians) {
        return false;
    }
    const auto stopped = session.explorer;
    const auto stoppedAt = session.motion.confirmed;
    constexpr double jumpSeconds = 0.5;
    if (requestPlanetAdvance(session, jumpSeconds) || !drainPlanet(session) ||
        !session.planetState.incidentSolarEnergy || session.planetState.materials == initialMaterials ||
        session.surfaceMap.materials != session.planetState.materials ||
        session.surfaceMap.inventory != session.planetState.materials->inventory ||
        session.surfaceMap.freeSurface.values != session.planetState.materials->inventory->surfaceDisplacementsMeters ||
        session.surfaceMap.materialSlice.flowSpeed.maximum <= 0. ||
        session.surfaceMap.visualRevision <= selectedRevision ||
        session.surfaceMap.cellVolume.values != selectedVolumes ||
        session.surfaceMap.solarEnergy.durationSeconds != jumpSeconds ||
        session.surfaceMap.solarEnergy.values != session.planetState.incidentSolarEnergy->joulesPerSquareMeter) {
        return false;
    }
    const auto& columns = session.planetState.materials->magmaOcean.cells;
    for (std::size_t index = 0; index < columns.size(); ++index) {
        const auto& column = columns[index];
        if (session.surfaceMap.magmaTemperature.values[index] != column.potentialTemperatureKelvin ||
            session.surfaceMap.magmaBuoyancy.values[index] != column.upperLayerBuoyancyMetersPerSecondSquared ||
            session.surfaceMap.meltFraction.values[index] != column.meltFraction) {
            return false;
        }
    }
    session.controls.heldKeys.reset();
    pose.yawRadians += 0.75;
    queuePlanetSurfaceMotion(session, late + SDL_NS_PER_SECOND, pose);
    if (!runPlayerStep(session)) {
        return false;
    }
    applyPlanetTimeControl(session, {Action::Live});
    if (!runPlayerStep(session)) {
        return false;
    }
    return session.explorer.chartMeters == stopped.chartMeters && session.explorer.yawRadians == stopped.yawRadians &&
           areSimulationClocksEqual(session.motion.confirmed, stoppedAt) && session.motion.held.forward == 0.0 &&
           areSimulationClocksEqual(session.playerTargetClock, stoppedAt) && session.timeline.completedTicks == 2;
}

bool verifyPlanetPacingAndRollback(const PlanetState& planet) {
    PlanetStepWorker worker;
    PlayerMotionWorker playerWorker;
    SurfaceTeleport teleport;
    PlanetSurfaceSessionState session;
    session.planetWorker = &worker;
    session.playerWorker = &playerWorker;
    session.teleport = &teleport;
    const auto origin = simulation::chronology::planetGenerationEnd;
    session.timeline.confirmedClock = session.timeline.targetClock = origin;
    session.planetState = planet;
    session.hasLanded = true;
    applyPlanetTimeControl(session, {Action::Live});
    constexpr auto period = SDL_NS_PER_SECOND / 128;
    const auto now = session.liveOriginNanoseconds + 16 * period;
    advanceLivePlanetClock(session, now);
    if (!session.computing || session.timeline.acceptedTicks != 1 || !drainDuePulses(session, now) ||
        session.timeline.completedTicks != 16 || !areSimulationClocksEqual(session.playerTargetClock, {0.125})) {
        return false;
    }
    // A movement backlog of one full batch stalls the source as well.
    advanceLivePlanetClock(session, now + 4 * period);
    if (session.computing || !runPlayerStep(session) || !areSimulationClocksEqual(session.motion.confirmed, {0.125})) {
        return false;
    }
    advanceLivePlanetClock(session, now + 8 * period);
    applyPlanetTimeControl(session, {Action::Pause});
    applyPlanetTimeControl(session, {Action::Live});
    if (!drainPlanet(session) || session.timeline.completedTicks != 17 ||
        !areSimulationClocksEqual(session.playerTargetClock, {17.0 / 128}) ||
        !areSimulationClocksEqual(session.timeline.confirmedClock, advanceSimulationClock(origin, 17.0 / 128))) {
        return false;
    }
    const auto previous = session.planetState.clock;
    advanceLivePlanetClock(session, session.liveOriginNanoseconds + period);
    if (!session.computing) {
        return false;
    }
    // Reject a live result whose world identity no longer matches the reservation.
    ++session.planetState.configuration.seed;
    if (drainPlanet(session) || worker.pendingStepProgressFraction() || !session.failed ||
        session.timeline.completedTicks != 17 || session.timeline.acceptedTicks != 17 ||
        !areSimulationClocksEqual(session.playerTargetClock, {17.0 / 128}) || session.snapshotRevision != 18 ||
        !areSimulationClocksEqual(session.timeline.targetClock, previous) ||
        !areSimulationClocksEqual(session.planetState.clock, previous)) {
        return false;
    }
    advancePlayerClock(session);
    if (!playerWorker.pending() || requestPlanetAdvance(session, 1.0) ||
        !resetPlanetToOrigin(session, session.planetState.configuration, false) ||
        session.planetState.incidentSolarEnergy || !session.surfaceMap.solarEnergy.values.empty() ||
        !session.surfaceMap.solarEnergy.colors.empty() || worker.pendingStepProgressFraction() ||
        requestPlanetAdvance(session, 2.0) || !drainPlanet(session) || !collectPlayerStep(session) ||
        !playerStopped(session) || !areSimulationClocksEqual(session.playerTargetClock, {})) {
        return false;
    }
    if (session.timeline.completedTicks != 1 || session.worldRunIdentifier != 2 ||
        session.surfaceMap.grid != session.planetState.grid || !surfaceObserverMatchesGrid(session) ||
        session.surfaceMap.magmaTemperature.values.size() != session.planetState.grid->totalCellCount ||
        session.surfaceMap.magmaBuoyancy.values.size() != session.planetState.grid->totalCellCount ||
        session.surfaceMap.cellVolume.values.size() != session.planetState.grid->totalCellCount ||
        session.surfaceMap.volumeDepthMeters != 0.0 ||
        session.surfaceMap.meltFraction.values.size() != session.planetState.grid->totalCellCount ||
        !areSimulationClocksEqual(session.planetState.clock, {2.0})) {
        return false;
    }
    applyPlanetTimeControl(session, {Action::Live});
    advanceLivePlanetClock(session, session.liveOriginNanoseconds + SDL_NS_PER_SECOND);
    // Overdue generation pulses restart at one tick without carrying the stall forward.
    if (!drainPlanet(session) || !runPlayerStep(session) || session.timeline.completedTicks != 2 ||
        !areSimulationClocksEqual(session.planetState.clock, {2.25})) {
        return false;
    }
    advanceLivePlanetClock(session, session.liveOriginNanoseconds + SDL_NS_PER_SECOND);
    if (!requestPlanetAdvance(session, 3.0) || session.runningClock || !drainPlanet(session) ||
        !runPlayerStep(session) || session.timeline.completedTicks != 3 ||
        !areSimulationClocksEqual(session.planetState.clock, {2.5})) {
        return false;
    }
    applyPlanetTimeControl(session, {Action::Live});
    advanceLivePlanetClock(session, session.liveOriginNanoseconds + SDL_NS_PER_SECOND);
    applyPlanetTimeControl(session, {Action::Jump, 3.0});
    return !session.runningClock && drainPlanet(session) && runPlayerStep(session) &&
           session.timeline.completedTicks == 5 && areSimulationClocksEqual(session.motion.confirmed, {0.75}) &&
           areSimulationClocksEqual(session.planetState.clock, {5.75});
}

} // namespace

bool verifyPlanetTicks() {
    const auto planet = livePlanetAtHandoff();
    if (!planet) {
        return false;
    }
    SurfaceExplorer slow, regular, fast;
    const bool synchronized = verifySlowPlanetTick() && verifyBoundedPacing(*planet) &&
                              verifyLandingDuringBatch(*planet) && verifyMovementBudget(*planet) &&
                              verifyFinalGenerationPulse(*planet);
    const bool atomic = verifyInterruptedTransfer(false) && verifyInterruptedTransfer(true) &&
                        verifyPlanetPacingAndRollback(*planet) && verifyRejectedMotion(*planet) &&
                        verifyResetLocation();
    const bool gravity = verifySurfaceFreeFall();
    const bool replay = verifyLiveSource(*planet, 30, slow) && verifyLiveSource(*planet, 60, regular) &&
                        verifyLiveSource(*planet, 144, fast) && slow.chartMeters == regular.chartMeters &&
                        slow.chartMeters == fast.chartMeters;
    const bool stationary =
        verifyJumpPreservesPlayer(false) && verifyJumpPreservesPlayer(true) && verifyPlacementDuringMotion();
    std::printf("[planet-ticks] synchronized %d, atomic %d, gravity %d, replay %d, jump preserves player %d\n",
                synchronized, atomic, gravity, replay, stationary);
    return synchronized && atomic && gravity && replay && stationary;
}
} // namespace derivean::application::test
