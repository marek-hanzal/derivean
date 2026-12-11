#include "planet-surface/fn/PublishPlanetSurfaceFrame.hpp"

#include "geography/fn/GeographicCoordinates.hpp"
#include "planet-chronology/constant/PlanetGenerationTime.hpp"
#include "planet-chronology/fn/ClassifyGeologicalEon.hpp"
#include "planet-chronology/fn/PlanPlanetAdvance.hpp"
#include "planet-generation-inspector/fn/BuildSecularThermalDiagnosticsReading.hpp"
#include "planet-generation-inspector/schema/PlanetGenerationDiagnosticsReading.hpp"
#include "planet-session/fn/BuildProbedPlanetCell.hpp"
#include "planet-session/fn/ResolvePlanetSessionStage.hpp"
#include "planet-surface-astronomy/fn/ComputePlanetSkyObserverPosition.hpp"
#include "planet-surface-astronomy/fn/ObserveSurfaceSky.hpp"
#include "planet-surface-inspector/schema/PlanetSurfaceInspectorReading.hpp"
#include "secular-thermal/constant/SecularThermalConstants.hpp"
#include "space-sky/fn/BuildPlanetSpaceSkyLayout.hpp"
#include "sphere/location/fn/LocateDelaunayCell.hpp"
#include "surface-destination/fn/SurfaceDestination.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "time/fn/SimulationClockOperations.hpp"

#include <chrono>
#include <span>

namespace derivean::application {

namespace {

using namespace engine::surfaceExplorer;
using namespace simulation::time;
using namespace simulation::chronology;
constexpr double planetSurfaceRadiusMeters = simulation::secularThermal::planetReferenceRadiusMeters;

} // namespace

std::size_t resolveExplorerCellIndex(const PlanetSurfaceSessionState& session) {
    if (session.secularThermalState.grid == nullptr || session.secularThermalState.cells.empty()) {
        return 0U;
    }
    const auto direction = surfaceExplorerDirection(session.explorer, planetSurfaceRadiusMeters);
    return simulation::sphere::locateVoronoiCell(*session.secularThermalState.grid,
                                                 {direction.x, direction.y, direction.z});
}

SurfaceSkyObservation readPlanetSurfaceSky(const PlanetSurfaceSessionState& session) {
    return observeSurfaceSky(session.astronomy,
                             computePlanetSkyObserverPosition(session.explorer, session.terrain, session.navigation,
                                                              planetSurfaceRadiusMeters),
                             planetSurfaceRadiusMeters);
}

PlanetSessionStage resolveCurrentPlanetSessionStage(const PlanetSurfaceSessionState& session) {
    return resolvePlanetSessionStage(session.launchMode, isPlanetGenerationComplete(session.timeline.confirmedClock),
                                     session.hasLanded, session.navigation.opened);
}

ProbedPlanetCell resolveCurrentProbedPlanetCell(const PlanetSurfaceSessionState& session,
                                                PlanetSessionStage sessionStage) {
    const bool usesGlobePick = session.navigation.opened && sessionStage != PlanetSessionStage::Generating;
    const glm::dvec3 probeDirection = usesGlobePick
                                          ? session.navigation.pickedSurfaceDirection.value_or(
                                                surfaceExplorerDirection(session.explorer, planetSurfaceRadiusMeters))
                                          : surfaceExplorerDirection(session.explorer, planetSurfaceRadiusMeters);
    const simulation::sphere::VoronoiSphereGrid* activeGrid =
        session.navigation.opened ? session.surfaceMap.grid.get() : nullptr;
    const std::span<const double> displayTemperatures =
        session.navigation.opened ? std::span<const double>(session.surfaceMap.temperature.values)
                                  : std::span<const double>{};
    return buildProbedPlanetCell(probeDirection, session.secularThermalState, &session.terrain,
                                 session.timeline.confirmedClock, session.astronomy.planet, activeGrid,
                                 displayTemperatures);
}

render::world::SpaceSkyLayout preparePlanetSurfaceFrame(PlanetSurfaceSessionState& session, double realSeconds,
                                                        float& localSurfaceTemperatureKelvinOut) {
    const auto sky = readPlanetSurfaceSky(session);
    const auto skyLayout = render::world::buildPlanetSpaceSkyLayout(session.astronomy, sky.moon, sky.solarEclipse,
                                                                    sky.lunarEclipse, planetSurfaceRadiusMeters);
    const std::size_t explorerCellIndex = resolveExplorerCellIndex(session);
    const bool hasCell = explorerCellIndex < session.secularThermalState.cells.size();
    const double localTemperature =
        hasCell ? session.secularThermalState.cells[explorerCellIndex].surfaceTemperatureKelvin : 0.0;
    const double localLithosphereThickness =
        hasCell ? session.secularThermalState.cells[explorerCellIndex].thermalLithosphereThicknessMeters : 0.0;
    localSurfaceTemperatureKelvinOut = static_cast<float>(localTemperature);

    if (!session.inspector->visible()) {
        return skyLayout;
    }
    const PlanetSessionStage sessionStage = resolveCurrentPlanetSessionStage(session);
    session.inspector->updateTelemetry({
        .isSimulationPaused = !session.runningClock,
        .worldElapsedSimulationClock = session.timeline.confirmedClock,
    });
    const auto playerDirection = surfaceExplorerDirection(session.explorer, planetSurfaceRadiusMeters);
    const auto playerCoordinates = simulation::sphere::computeGeographicCoordinatesDegrees(
        {playerDirection.x, playerDirection.y, playerDirection.z});
    const auto probedCell = resolveCurrentProbedPlanetCell(session, sessionStage);
    session.inspector->publishSurfaceSolarClock(session.timeline.confirmedClock, playerCoordinates.longitudeDegrees,
                                                session.astronomy.planet);
    session.inspector->publishSurfaceMoon(sky.moon);
    session.inspector->publishSurfaceEclipse(sky, !session.navigation.opened);

    const bool showMapInterface = session.navigation.opened && sessionStage != PlanetSessionStage::Generating;
    session.inspector->publishPlanetMap(showMapInterface, session.navigation.mapMode, session.surfaceMap,
                                        probedCell.gridCellIndex,
                                        session.launchMode == PlanetLaunchMode::GenerationInspector);
    session.inspector->publishPlanetGridControls(
        showMapInterface && session.launchMode == PlanetLaunchMode::GenerationInspector,
        session.navigation.globeSubdivisionLevel,
        session.surfaceMap.grid != nullptr ? session.surfaceMap.grid->totalCellCount : 0U,
        session.surfaceMap.grid != nullptr ? session.surfaceMap.grid->edges.size() : 0U,
        session.navigation.showRegionGrid, session.navigation.showVectorOverlay, session.navigation.showEdgeOverlay);
    session.inspector->publishPlanetEvents(showMapInterface, session.navigation.camera, session.planetEvents,
                                           realSeconds);
    session.inspector->publishPlanetSurfaceOverlay(
        session.navigation.opened, session.controls.lookCaptured, session.runningClock,
        session.computing || session.advancing, session.failed,
        isPlanetGenerationComplete(session.timeline.confirmedClock),
        session.advancing && isPlanetGenerationComplete(session.timeline.confirmedClock)
            ? computeSimulationClockDifferenceSeconds(session.timeline.targetClock, session.timeline.confirmedClock)
            : 0.0,
        sessionStage, session.launchMode, session.controls.movementBlocksAdvance);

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
        .generationProgressFraction = computePlanetGenerationProgressFraction(
            session.computing ? session.progressClock : session.timeline.confirmedClock),
        .impactSeed = session.activeImpactSeed,
        .navigationOpen = session.navigation.opened,
        .computing = session.computing || session.advancing,
        .failed = session.failed,
        .benchmark = liveBenchmark,
        .probedCell = probedCell,
        .secularThermal = buildSecularThermalDiagnosticsReading(session.secularThermalState, probedCell.unitDirection,
                                                                probedCell.secularCellIndex),
    });
    if (session.inspector->planetSurfaceInspectorVisible()) {
        session.inspector->publishPlanetSurfaceReadings({
            .playerDirection = playerDirection,
            .cellIndex = explorerCellIndex,
            .surfaceTemperatureKelvin = localTemperature,
            .lithosphereThicknessMeters = localLithosphereThickness,
            .groundElevationMeters =
                readSurfaceExplorerGroundElevationMeters(session.explorer, planetSurfaceRadiusMeters, &session.terrain),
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
