#include "planet-surface/fn/PublishPlanetSurfaceFrame.hpp"

#include "geography/fn/GeographicCoordinates.hpp"
#include "orbit/time/type/DesktopTimeControl.hpp"
#include "planet-chronology/constant/PlanetGenerationTime.hpp"
#include "planet-chronology/fn/ClassifyGeologicalEon.hpp"
#include "planet-chronology/fn/PlanPlanetAdvance.hpp"
#include "planet-event-mcp/fn/ReadPlanetEventsMcp.hpp"
#include "planet-generation-inspector/fn/BuildSecularThermalDiagnosticsReading.hpp"
#include "planet-generation-inspector/schema/PlanetGenerationDiagnosticsReading.hpp"
#include "planet-session/fn/BuildProbedPlanetCell.hpp"
#include "planet-session/fn/ResolvePlanetSessionStage.hpp"
#include "planet-surface-astronomy/fn/ComputePlanetSkyObserverPosition.hpp"
#include "planet-surface-astronomy/fn/ObserveSurfaceSky.hpp"
#include "planet-surface-inspector/schema/PlanetSurfaceInspectorReading.hpp"
#include "planet-surface-mcp/fn/BuildPlanetMcpState.hpp"
#include "planet-surface/fn/AdvancePlanetSurfaceTimeline.hpp"
#include "post-impact-planet/fn/PostImpactPlanetGrid.hpp"
#include "space-sky/fn/BuildPlanetSpaceSkyLayout.hpp"
#include "surface-destination/fn/SurfaceDestination.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "time/fn/SimulationClockOperations.hpp"

#include <chrono>
#include <limits>
#include <span>

namespace derivean::application {

namespace {

using namespace engine::surfaceExplorer;
using namespace simulation::time;
using namespace simulation::chronology;
using TimeAction = orbit::DesktopTimeControl::Action;
constexpr double planetSurfaceRadiusMeters = simulation::postImpact::surfaceRadiusMeters;

[[nodiscard]] std::size_t resolveExplorerRegionIndex(const PlanetSurfaceSessionState& session) {
    const auto direction = surfaceExplorerDirection(session.explorer, planetSurfaceRadiusMeters);
    return simulation::postImpact::locatePostImpactPlanetRegion({direction.x, direction.y, direction.z});
}

} // namespace

SurfaceSkyObservation readPlanetSurfaceSky(const PlanetSurfaceSessionState& session) {
    return observeSurfaceSky(session.astronomy,
                             computePlanetSkyObserverPosition(session.explorer, session.terrain, session.navigation,
                                                              planetSurfaceRadiusMeters),
                             planetSurfaceRadiusMeters);
}

PlanetSessionStage resolveCurrentPlanetSessionStage(const PlanetSurfaceSessionState& session) {
    return resolvePlanetSessionStage(session.launchMode, isPlanetGenerationComplete(session.confirmedClock),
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
    return buildProbedPlanetCell(probeDirection, session.coolingReadings, *session.terrain.regions,
                                 session.confirmedClock, session.astronomy.planet, planetSurfaceRadiusMeters,
                                 activeGrid, displayTemperatures);
}

McpTools buildPlanetSurfaceMcpTools(PlanetSurfaceSessionState& session) {
    return McpTools{
        .minimumStepSeconds = 1.0e-6,
        .maximumStepSeconds = std::numeric_limits<double>::max(),
        .readingsDescription =
            "The planet reports failed if the cooling worker rejects a step. Planet radiated and absorbed joules are "
            "cumulative since impact. "
            "The temperature extremes cover the planet's regions. Player ground elevation is measured from the "
            "reference sphere, "
            "and player altitude from the local ground. Each lid contact reports its shear bands and the signed voxel "
            "step. "
            "Lid support work and energy are in joules across the whole rim. Lid transport reports the balanced "
            "substrate "
            "volume and mass exchange and the translated occupied columns after the rim closes. Melt cooling reads the "
            "accepted planetary pressure, cover displacement and energy accounts. Regional 42-cell conservationLedger "
            "and independent 2,562-cell secularThermal deep-interior balance (no cross-model energy transfer), "
            "geological eon, probed cell, session stage, and wall-time benchmark metrics are exposed on every state "
            "poll. "
            "Generation stops at generationEndSeconds. Live fast-forward publishes intermediate samples and has a "
            "lower maximumAdvanceSeconds.",
        .readState =
            [&session] {
                const auto& reportedTarget = session.advancing   ? session.targetClock
                                             : session.computing ? session.requestedClock
                                                                 : session.confirmedClock;
                const PlanetSessionStage sessionStage = resolveCurrentPlanetSessionStage(session);
                const auto probed = resolveCurrentProbedPlanetCell(session, sessionStage);
                const auto secularReading =
                    buildSecularThermalDiagnosticsReading(session.secularThermalState, probed.unitDirection);
                return buildPlanetMcpState({
                    .coolingReadings = session.coolingReadings,
                    .regionalRelief = *session.terrain.regions,
                    .conservationLedger = session.conservationLedger,
                    .astronomy = session.astronomy,
                    .skyObservation = readPlanetSurfaceSky(session),
                    .confirmedClock = session.confirmedClock,
                    .reportedTargetClock = reportedTarget,
                    .benchmark = session.benchmark,
                    .probedCell = probed,
                    .secularThermal = &secularReading,
                    .launchMode = session.launchMode,
                    .sessionStage = sessionStage,
                    .activeImpactSeed = session.activeImpactSeed,
                    .playerRegionIndex = resolveExplorerRegionIndex(session),
                    .playerGroundElevationMeters = readSurfaceExplorerGroundElevationMeters(
                        session.explorer, planetSurfaceRadiusMeters, &session.terrain),
                    .playerAltitudeMeters = session.explorer.altitudeMeters,
                    .radiusMeters = planetSurfaceRadiusMeters,
                    .runningClock = session.runningClock,
                    .computing = session.computing || session.advancing,
                    .failed = session.failed,
                });
            },
        .step =
            [&session](double durationSeconds) {
                return requestPlanetAdvance(session, durationSeconds);
            },
        .setRunning = [&session](bool running) -> const char* {
            applyPlanetTimeControl(session, {running ? TimeAction::Live : TimeAction::Pause});
            return nullptr;
        },
        .reset =
            [&session] {
                applyPlanetTimeControl(session, {TimeAction::Reset});
            },
        .findPlanetEvents =
            [&session](double minimumMeters, auto kind) {
                return readPlanetEventsMcp(session.planetEvents, session.activeImpactSeed, session.confirmedClock,
                                           minimumMeters, kind);
            },
        .applyCoveredMelt =
            [&session](double massFraction, double releaseFraction) {
                return applyPlanetCoveredMelt(session, massFraction, releaseFraction);
            },
    };
}

render::world::SpaceSkyLayout publishPlanetSurfaceHud(PlanetSurfaceSessionState& session, double realSeconds,
                                                      float& localSurfaceTemperatureKelvinOut) {
    const PlanetSessionStage sessionStage = resolveCurrentPlanetSessionStage(session);
    session.inspector->updateTelemetry({
        .isSimulationPaused = !session.runningClock,
        .worldElapsedSimulationClock = session.confirmedClock,
    });
    const auto playerDirection = surfaceExplorerDirection(session.explorer, planetSurfaceRadiusMeters);
    const auto playerCoordinates = simulation::sphere::computeGeographicCoordinatesDegrees(
        {playerDirection.x, playerDirection.y, playerDirection.z});
    const auto sky = readPlanetSurfaceSky(session);
    const auto skyLayout = render::world::buildPlanetSpaceSkyLayout(session.astronomy, sky.moon, sky.solarEclipse,
                                                                    sky.lunarEclipse, planetSurfaceRadiusMeters);
    const auto probedCell = resolveCurrentProbedPlanetCell(session, sessionStage);
    session.inspector->publishSurfaceSolarClock(session.confirmedClock, playerCoordinates.longitudeDegrees,
                                                session.astronomy.planet);
    session.inspector->publishSurfaceMoon(sky.moon);
    session.inspector->publishSurfaceEclipse(sky, !session.navigation.opened);

    const std::size_t region = resolveExplorerRegionIndex(session);
    const double localTemperature = session.coolingReadings.surfaceTemperaturesKelvin[region];
    localSurfaceTemperatureKelvinOut = static_cast<float>(localTemperature);

    const bool showMapInterface = session.navigation.opened && sessionStage != PlanetSessionStage::Generating;
    session.inspector->publishPlanetMap(showMapInterface, session.navigation.mapMode, session.surfaceMap,
                                        probedCell.gridCellIndex, probedCell.regionIndex,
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
        session.computing || session.advancing, session.failed, isPlanetGenerationComplete(session.confirmedClock),
        session.advancing && isPlanetGenerationComplete(session.confirmedClock)
            ? computeSimulationClockDifferenceSeconds(session.targetClock, session.confirmedClock)
            : 0.0,
        sessionStage, session.launchMode);

    GenerationBenchmarkMetrics liveBenchmark = session.benchmark;
    if (session.activeGenerationStepStart && session.computing && !isPlanetGenerationComplete(session.confirmedClock)) {
        liveBenchmark.cumulativeGenerationWallMilliseconds +=
            std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() -
                                                      *session.activeGenerationStepStart)
                .count();
    }
    session.inspector->publishPlanetGenerationDiagnostics({
        .launchMode = session.launchMode,
        .sessionStage = sessionStage,
        .geologicalEon = classifyGeologicalEon(session.confirmedClock),
        .elapsedYears = toApproximateTotalSeconds(session.confirmedClock) / secondsPerJulianYear,
        .generationProgressFraction = computePlanetGenerationProgressFraction(session.confirmedClock),
        .impactSeed = session.activeImpactSeed,
        .navigationOpen = session.navigation.opened,
        .computing = session.computing || session.advancing,
        .failed = session.failed,
        .conservationLedger = session.conservationLedger,
        .benchmark = liveBenchmark,
        .probedCell = probedCell,
        .secularThermal = buildSecularThermalDiagnosticsReading(session.secularThermalState, probedCell.unitDirection),
    });
    if (session.inspector->planetSurfaceInspectorVisible()) {
        session.inspector->publishPlanetSurfaceReadings({
            .playerDirection = playerDirection,
            .regionIndex = region,
            .regionalTemperatureKelvin = localTemperature,
            .regionalSolidDepthMeters = session.coolingReadings.surfaceContraction[region].solidDepthMeters,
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
