#include "planet-surface/fn/PublishPlanetSurfaceFrame.hpp"

#include "geography/fn/GeographicCoordinates.hpp"
#include "planet-chronology/constant/PlanetGenerationTime.hpp"
#include "planet-chronology/fn/ClassifyGeologicalEon.hpp"
#include "planet-chronology/fn/PlanPlanetAdvance.hpp"
#include "planet-generation-inspector/schema/PlanetGenerationDiagnosticsReading.hpp"
#include "planet-session/fn/BuildProbedPlanetCell.hpp"
#include "planet-session/fn/ResolvePlanetSessionStage.hpp"
#include "planet-surface-astronomy/fn/ComputePlanetSkyObserverPosition.hpp"
#include "planet-surface-astronomy/fn/ObserveSurfaceSky.hpp"
#include "planet-surface-inspector/schema/PlanetSurfaceInspectorReading.hpp"
#include "space-sky/fn/BuildPlanetSpaceSkyLayout.hpp"
#include "sphere/location/fn/LocateDelaunayCell.hpp"
#include "surface-destination/fn/SurfaceDestination.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "time/fn/SimulationClockOperations.hpp"

#include <chrono>

namespace derivean::application {

namespace {

using namespace engine::surfaceExplorer;
using namespace simulation::time;
using namespace simulation::chronology;

} // namespace

std::size_t resolveExplorerCellIndex(const PlanetSurfaceSessionState& session) {
    if (!session.planetState.grid || session.planetState.grid->totalCellCount == 0U) {
        return 0U;
    }
    const auto direction = surfaceExplorerDirection(session.explorer, session.planetState.grid->planetRadiusMeters);
    return simulation::sphere::locateVoronoiCell(*session.planetState.grid, {direction.x, direction.y, direction.z});
}

SurfaceSkyObservation readPlanetSurfaceSky(const PlanetSurfaceSessionState& session) {
    const double radiusMeters = session.planetState.grid->planetRadiusMeters;
    return observeSurfaceSky(
        session.planetState.astronomy,
        computePlanetSkyObserverPosition(session.explorer, *session.terrain, session.navigation, radiusMeters),
        radiusMeters);
}

PlanetSessionStage resolveCurrentPlanetSessionStage(const PlanetSurfaceSessionState& session) {
    return resolvePlanetSessionStage(session.launchMode, isPlanetGenerationComplete(session.timeline.confirmedClock),
                                     session.hasLanded, session.navigation.opened);
}

ProbedPlanetCell resolveCurrentProbedPlanetCell(const PlanetSurfaceSessionState& session,
                                                PlanetSessionStage sessionStage) {
    const bool usesGlobePick = session.navigation.opened && sessionStage != PlanetSessionStage::Generating;
    const auto playerDirection =
        surfaceExplorerDirection(session.explorer, session.planetState.grid->planetRadiusMeters);
    const auto probeDirection =
        usesGlobePick ? session.navigation.pickedSurfaceDirection.value_or(playerDirection) : playerDirection;
    return buildProbedPlanetCell(probeDirection, session.planetState);
}

render::world::SpaceSkyLayout preparePlanetSurfaceFrame(PlanetSurfaceSessionState& session, double realSeconds) {
    const double radiusMeters = session.planetState.grid->planetRadiusMeters;
    const auto sky = readPlanetSurfaceSky(session);
    const auto skyLayout = render::world::buildPlanetSpaceSkyLayout(session.planetState.astronomy, sky.moon,
                                                                    sky.solarEclipse, sky.lunarEclipse, radiusMeters);
    if (!session.inspector->visible()) {
        return skyLayout;
    }
    const PlanetSessionStage sessionStage = resolveCurrentPlanetSessionStage(session);
    session.inspector->updateTelemetry({
        .isSimulationPaused = !session.runningClock,
        .worldElapsedSimulationClock = session.timeline.confirmedClock,
    });
    const auto playerDirection = surfaceExplorerDirection(session.explorer, radiusMeters);
    const auto playerCoordinates = simulation::sphere::computeGeographicCoordinatesDegrees(
        {playerDirection.x, playerDirection.y, playerDirection.z});
    const auto probedCell = resolveCurrentProbedPlanetCell(session, sessionStage);
    session.inspector->publishSurfaceSolarClock(session.timeline.confirmedClock, playerCoordinates.longitudeDegrees,
                                                session.planetState.astronomy.planet);
    session.inspector->publishSurfaceMoon(sky.moon);
    session.inspector->publishSurfaceEclipse(sky, !session.navigation.opened);

    const bool showMapInterface = session.navigation.opened && sessionStage != PlanetSessionStage::Generating;
    session.inspector->publishPlanetMap(showMapInterface, session.navigation.mapMode, session.surfaceMap,
                                        probedCell.gridCellIndex, !session.planetEvents.empty());
    session.inspector->publishPlanetGridControls(
        showMapInterface && session.launchMode == PlanetLaunchMode::GenerationInspector,
        session.planetState.configuration.subdivisionLevel,
        session.surfaceMap.grid != nullptr ? session.surfaceMap.grid->totalCellCount : 0U,
        session.surfaceMap.grid != nullptr ? session.surfaceMap.grid->edges.size() : 0U,
        session.navigation.showRegionGrid);
    session.inspector->publishPlanetEvents(showMapInterface, session.navigation.camera, session.planetEvents,
                                           realSeconds);
    const auto pendingStepProgressFraction = session.planetWorker->pendingStepProgressFraction();
    session.inspector->publishPlanetSurfaceOverlay(
        session.navigation.opened, session.controls.lookCaptured, session.runningClock,
        session.computing && (session.advancing || !session.runningClock), session.failed || session.playerMotionFailed,
        isPlanetGenerationComplete(session.timeline.confirmedClock),
        session.advancing && isPlanetGenerationComplete(session.timeline.confirmedClock)
            ? computeSimulationClockDifferenceSeconds(session.timeline.targetClock, session.timeline.confirmedClock)
            : 0.0,
        sessionStage, session.launchMode, pendingStepProgressFraction);

    GenerationBenchmarkMetrics liveBenchmark = session.benchmark;
    if (session.activeGenerationStepStart && session.computing &&
        !isPlanetGenerationComplete(session.timeline.confirmedClock)) {
        liveBenchmark.cumulativeGenerationWallMilliseconds +=
            std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() -
                                                      *session.activeGenerationStepStart)
                .count();
    }
    session.inspector->publishPlanetGenerationDiagnostics({
        .launchMode = session.launchMode,
        .sessionStage = sessionStage,
        .geologicalEon = classifyGeologicalEon(session.timeline.confirmedClock),
        .elapsedYears = toApproximateTotalSeconds(session.timeline.confirmedClock) / secondsPerJulianYear,
        .generationProgressFraction = computePlanetGenerationProgressFraction(session.timeline.confirmedClock),
        .pendingStepProgressFraction = pendingStepProgressFraction,
        .seed = session.planetState.configuration.seed,
        .navigationOpen = session.navigation.opened,
        .computing = session.computing,
        .failed = session.failed,
        .benchmark = liveBenchmark,
        .probedCell = probedCell,
    });
    if (session.inspector->planetSurfaceInspectorVisible()) {
        session.inspector->publishPlanetSurfaceReadings({
            .playerDirection = playerDirection,
            .cellIndex = resolveExplorerCellIndex(session),
            .groundElevationMeters =
                readSurfaceExplorerGroundElevationMeters(session.explorer, radiusMeters, session.terrain.get()),
            .altitudeMeters = session.explorer.altitudeMeters,
            .verticalMetersPerSecond = session.explorer.radialVelocityMetersPerSecond,
            .cruiseMetersPerSecond = session.controls.cruiseMetersPerSecond,
            .flying = session.explorer.flying,
            .visibleSurfaceChunks =
                session.navigation.opened ? std::nullopt : std::optional{session.renderer->visibleChunkCount()},
        });
    }
    return skyLayout;
}

} // namespace derivean::application
