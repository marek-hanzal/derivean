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
#include "planet-surface-map/fn/ReadMapMaterial.hpp"
#include "planet-surface-map/fn/SelectPlanetSurfaceMapLayer.hpp"
#include "planet-surface/fn/AdvancePlanetSurfaceTimeline.hpp"
#include "space-sky/fn/BuildPlanetSpaceSkyLayout.hpp"
#include "surface-destination/fn/SurfaceDestination.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "time/fn/SimulationClockOperations.hpp"
#include "world-grid/fn/WorldGrid.hpp"

#include <chrono>

namespace derivean::application {

namespace {

using namespace engine::surfaceExplorer;
using namespace simulation::time;
using namespace simulation::chronology;

} // namespace

std::optional<std::size_t> resolveExplorerCellIndex(const PlanetSurfaceSessionState& session) {
    if (!session.planetState.grid || session.planetState.grid->totalCellCount == 0U) {
        return {};
    }
    const auto direction = surfaceExplorerDirection(session.explorer, session.planetState.grid->planetRadiusMeters);
    const auto cellIndex = world::locateSurfaceCell(*session.planetState.grid, {direction.x, direction.y, direction.z});
    if (cellIndex >= session.planetState.grid->totalCellCount) {
        return {};
    }
    return cellIndex;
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

std::optional<ProbedPlanetCell> resolveCurrentProbedPlanetCell(const PlanetSurfaceSessionState& session,
                                                               PlanetSessionStage sessionStage) {
    if (!session.planetState.grid) {
        return {};
    }
    const bool usesGlobePick = session.navigation.opened && sessionStage != PlanetSessionStage::Generating;
    const auto playerDirection =
        surfaceExplorerDirection(session.explorer, session.planetState.grid->planetRadiusMeters);
    const auto probeDirection =
        usesGlobePick ? session.navigation.pickedSurfaceDirection.value_or(playerDirection) : playerDirection;
    auto probe = buildProbedPlanetCell(probeDirection, session.planetState);
    if (!probe || probe->gridCellIndex >= session.surfaceMap.cellVolume.values.size()) {
        return {};
    }
    probe->volumeDepthMeters = session.surfaceMap.volumeDepthMeters;
    probe->gridCellVolumeCubicMeters = session.surfaceMap.cellVolume.values[probe->gridCellIndex];
    probe->material = render::world::readMapMaterial(session.surfaceMap, probe->gridCellIndex);
    if (render::world::hasHydrostaticLayers(session.surfaceMap)) {
        probe->hydrostatics = session.surfaceMap.hydrostatics->selected;
    }
    return probe;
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
    if (!probedCell) {
        // A missing probe must also remove the previous map section from the screen.
        session.inspector->publishPlanetMap(false, session.navigation.mapMode, session.surfaceMap,
                                            session.planetState.grid->totalCellCount);
        return skyLayout;
    }
    session.inspector->publishSurfaceSolarClock(session.timeline.confirmedClock, playerCoordinates.longitudeDegrees,
                                                session.planetState.astronomy.planet);
    session.inspector->publishSurfaceMoon(sky.moon);
    session.inspector->publishSurfaceEclipse(sky, !session.navigation.opened);

    const bool showMapInterface = session.navigation.opened && sessionStage != PlanetSessionStage::Generating;
    session.inspector->publishPlanetMap(showMapInterface, session.navigation.mapMode, session.surfaceMap,
                                        probedCell->gridCellIndex, !session.planetEvents.empty(),
                                        session.planetState.materials);
    session.inspector->publishPlanetGridControls(
        showMapInterface && session.launchMode == PlanetLaunchMode::GenerationInspector,
        session.planetState.grid->panelWidth, session.planetState.grid->totalCellCount,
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
        .timelineIdle = isPlanetTimelineIdle(session),
        .failed = session.failed,
        .benchmark = liveBenchmark,
        .probedCell = *probedCell,
    });
    if (session.inspector->planetSurfaceInspectorVisible()) {
        const auto explorerCellIndex = resolveExplorerCellIndex(session);
        if (!explorerCellIndex) {
            return skyLayout;
        }
        session.inspector->publishPlanetSurfaceReadings({
            .playerDirection = playerDirection,
            .cellIndex = *explorerCellIndex,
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
