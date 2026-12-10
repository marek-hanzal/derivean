#include "planet-surface/fn/RunPlanetSurface.hpp"

#include "astronomy/fn/PlanetaryAstronomy.hpp"
#include "device/service/GraphicsDevice.hpp"
#include "input/service/DesktopEventQueue.hpp"
#include "input/viewport/fn/DesktopViewportMetrics.hpp"
#include "mcp/service/McpSession.hpp"
#include "planet-conservation/fn/ComputePlanetConservationLedger.hpp"
#include "planet-surface-astronomy/fn/KeepGlobeCameraOutsideMoon.hpp"
#include "planet-surface-clock/fn/EvaluateSurfaceCooling.hpp"
#include "planet-surface-frame/fn/RenderPlanetSurfaceFrame.hpp"
#include "planet-surface-input/fn/HandlePlanetSurfaceInput.hpp"
#include "planet-surface-navigation/fn/CenterSurfaceNavigation.hpp"
#include "planet-surface-site/fn/BuildSurfaceSpawn.hpp"
#include "planet-surface/fn/AdvancePlanetSurfaceTimeline.hpp"
#include "planet-surface/fn/BuildPlanetSurfaceMcpTools.hpp"
#include "planet-surface/fn/ProcessPlanetSurfaceEvents.hpp"
#include "planet-surface/fn/PublishPlanetCoolingSnapshot.hpp"
#include "planet-surface/fn/PublishPlanetSurfaceFrame.hpp"
#include "planet-surface/schema/PlanetSurfaceSessionState.hpp"
#include "post-impact-astronomy/fn/MakePostImpactOrbitConfiguration.hpp"
#include "post-impact-planet/fn/PostImpactPlanetGrid.hpp"
#include "regional-lid-events/fn/ReadRegionalLidEvents.hpp"
#include "regional-surface-relief/fn/BuildRegionalSurfaceRelief.hpp"
#include "sphere/constant/PlanetaryGridResolution.hpp"
#include "sphere/fn/BuildVoronoiSphereGrid.hpp"
#include "surface-chunk-stream/constant/SurfaceChunkResolution.hpp"
#include "surface-chunk-stream/fn/UpdateSurfaceChunkStream.hpp"
#include "surface-destination/fn/SurfaceDestination.hpp"
#include "surface-explorer/constant/SurfaceExplorerSettings.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <exception>
#include <thread>
#include <utility>

namespace derivean::application {

namespace {

using namespace engine::surfaceExplorer;
constexpr double planetSurfaceRadiusMeters = simulation::postImpact::surfaceRadiusMeters;

} // namespace

int runPlanetSurface(SDL_Window* window, PlanetLaunchMode launchMode, McpSession* mcp) try {
    const auto viewport = input::readDesktopViewport(window);
    input::DesktopEventQueue events;
    if (!viewport || !events.initialize(window)) {
        std::fprintf(stderr, "[surface] Desktop initialization failed: %s\n", SDL_GetError());
        return 1;
    }

    render::device::GraphicsDevice graphicsDevice;
    render::world::PlanetSurfaceRenderer renderer;
    ui::DiagnosticHud inspector;
    SurfaceTeleport teleport;
    if (!graphicsDevice.initialize(window) || !renderer.initialize(graphicsDevice) ||
        !teleport.initialize(graphicsDevice) ||
        !inspector.initialize(graphicsDevice, viewport->pixelWidth, viewport->pixelHeight,
                              input::computeWindowPixelDensity(*viewport), "ui/planet-surface.rml") ||
        !inspector.initializeImpactSeedControls() || !inspector.initializePlanetEventControls() ||
        !inspector.initializePlanetSurfaceInspector() || !inspector.initializePlanetLandingControls() ||
        !inspector.initializePlanetGridControls()) {
        std::fprintf(stderr, "[surface] Renderer initialization failed: %s\n", SDL_GetError());
        return 1;
    }

    const std::uint64_t initialImpactSeed = simulation::postImpact::referenceImpactThermalSeed;
    auto initialPlanet = evaluateSurfaceCooling({{}, initialImpactSeed, std::nullopt});
    if (!initialPlanet) {
        std::fprintf(stderr, "[surface] Could not initialize the post-impact planet.\n");
        return 1;
    }

    SurfacePlayerCollision collision;
    SurfaceCoolingWorker coolingWorker;
    PlanetSurfaceSessionState session{};
    session.window = window;
    session.launchMode = launchMode;
    session.automatedPlayerMcp = launchMode == PlanetLaunchMode::Player && mcp != nullptr;
    session.viewport = *viewport;
    session.renderer = &renderer;
    session.inspector = &inspector;
    session.teleport = &teleport;
    session.collision = &collision;
    session.coolingWorker = &coolingWorker;
    session.explorer = buildSurfaceSpawn();
    session.activeImpactSeed = initialImpactSeed;
    session.initialPlanet = *initialPlanet;
    session.coolingReadings = *initialPlanet;
    session.conservationLedger = simulation::planetConservation::computePlanetConservationLedger(
        session.coolingReadings, simulation::postImpact::postImpactPlanetGrid());
    session.terrain.regions = buildRegionalSurfaceRelief(session.coolingReadings, planetSurfaceRadiusMeters);
    session.secularThermalState = makeInitialPlanetSecularThermalState(session.activeImpactSeed);
    session.surfaceMap = buildActivePlanetSurfaceMap(session, session.coolingReadings, *session.terrain.regions);
    session.planetEvents = engine::planetEvent::readRegionalLidEvents(session.coolingReadings, *session.terrain.regions,
                                                                      planetSurfaceRadiusMeters);
    session.hasLanded = session.automatedPlayerMcp;
    session.orbitConfiguration = simulation::astronomy::makePostImpactOrbitConfiguration();
    session.orbitConfiguration.modernSolarCoronaDensityModel =
        simulation::astronomy::SolarCoronaDensityModel::PredictiveScienceEclipse2020;
    session.astronomy =
        simulation::astronomy::evaluatePlanetSkyAstronomy(session.orbitConfiguration, session.astronomyClock);

    inspector.publishPlanetSize(session.coolingReadings);
    inspector.publishPostImpactPlanetOrigin(session.coolingReadings.origin);
    const McpTools mcpTools = buildPlanetSurfaceMcpTools(session);

    std::jthread highDetailGridPrewarmThread;
    if (launchMode == PlanetLaunchMode::GenerationInspector) {
        const float aspectRatio =
            input::computeDrawableAspectRatio(session.viewport.pixelWidth, session.viewport.pixelHeight);
        session.navigation.opened = true;
        session.navigation.mapMode = engine::camera::OrbitalDiagnosticOverlayMode::ThermalState;
        session.navigation.globeSubdivisionLevel = simulation::sphere::standardPlanetarySubdivisionLevel;
        session.navigation.showRegionGrid = true;
        session.navigation.showVectorOverlay = true;
        session.navigation.showEdgeOverlay = true;
        session.surfaceMap = buildActivePlanetSurfaceMap(session, session.coolingReadings, *session.terrain.regions);
        highDetailGridPrewarmThread = std::jthread([] {
            static_cast<void>(simulation::sphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(
                simulation::sphere::highDetailPlanetarySubdivisionLevel, planetSurfaceRadiusMeters));
        });
        centerSurfaceNavigationOn(session.navigation.camera,
                                  surfaceExplorerDirection(session.explorer, planetSurfaceRadiusMeters), aspectRatio);
        keepGlobeCameraOutsideMoon(session.navigation.camera, session.astronomy.moon, planetSurfaceRadiusMeters);
        if (!inspector.planetSurfaceInspectorVisible()) {
            inspector.togglePlanetSurfaceInspector();
        }
    } else if (!session.automatedPlayerMcp) {
        startPlayerGenerationSession(session);
    }

    const double chartHorizonMeters =
        outerSurfaceChartExtentMeters - reanchorDistanceMeters - surfaceStreamAnchorStepMeters;
    const double maximumAltitudeMeters =
        std::hypot(planetSurfaceRadiusMeters, chartHorizonMeters) - planetSurfaceRadiusMeters - eyeHeightMeters;
    auto previousFrame = SDL_GetTicksNS();
    while (session.controls.running) {
        const auto now = SDL_GetTicksNS();
        const double realSeconds = static_cast<double>(now - previousFrame) / static_cast<double>(SDL_NS_PER_SECOND);
        previousFrame = now;

        processPlanetSurfaceEvents(session, events);
        if (!session.controls.running) {
            break;
        }

        pollPlanetCoolingWorker(session);
        if (mcp && !mcp->poll(mcpTools)) {
            break;
        }
        advanceLivePlanetClock(session, realSeconds);

        session.navigation.sessionStage = resolveCurrentPlanetSessionStage(session);
        teleport.applyCompleted(session.explorer, planetSurfaceRadiusMeters);
        if (!session.navigation.opened) {
            advanceSurfaceExplorer(collision, session.explorer, readPlanetSurfaceMotion(session.controls),
                                   planetSurfaceRadiusMeters,
                                   simulation::postImpact::surfaceGravityMetersPerSecondSquared, maximumAltitudeMeters,
                                   std::min(realSeconds, 0.1), &session.terrain);
            updateSurfaceChunkStream(session.stream, session.explorer.chartMeters);
        }

        float localSurfaceTemperatureKelvin = 0.0f;
        const auto skyLayout = publishPlanetSurfaceHud(session, realSeconds, localSurfaceTemperatureKelvin);
        if (!renderSurfaceFrame(window, graphicsDevice, renderer, inspector, session.explorer, session.stream,
                                session.navigation, localSurfaceTemperatureKelvin, session.terrain, session.surfaceMap,
                                session.controls, teleport, skyLayout)) {
            std::fprintf(stderr, "[surface] Could not draw the frame: %s\n", SDL_GetError());
            return 1;
        }
    }
    return 0;
} catch (const std::exception& error) {
    std::fprintf(stderr, "[surface] Surface gameplay failed: %s\n", error.what());
    return 1;
}

} // namespace derivean::application
