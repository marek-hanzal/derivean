// 645 lines. Cohesive desktop frame loop coordinating the single confirmed simulation snapshot across the unified globe, cooling worker, MCP bridge, HUD, and 3D explorer; pure lifecycle, guard, transition, and MCP-serialization rules live in dedicated microdomains.
#include "planet-surface/fn/RunPlanetSurface.hpp"
#include "planet-surface-site/fn/BuildSurfaceSpawn.hpp"

#include "astronomy/fn/PlanetaryAstronomy.hpp"
#include "astronomy/schema/PlanetSkyAstronomyState.hpp"
#include "astronomy/type/PlanetaryOrbitConfiguration.hpp"
#include "device/service/GraphicsDevice.hpp"
#include "geography/fn/GeographicCoordinates.hpp"
#include "input/service/DesktopEventQueue.hpp"
#include "input/viewport/fn/DesktopViewportMetrics.hpp"
#include "mcp/service/McpSession.hpp"
#include "mcp/type/McpTools.hpp"
#include "orbit/time/constant/DesktopTimeJumpPresets.hpp"
#include "planet-chronology/fn/ClassifyGeologicalEon.hpp"
#include "planet-chronology/fn/PlanPlanetAdvance.hpp"
#include "planet-conservation/fn/ComputePlanetConservationLedger.hpp"
#include "planet-event-mcp/fn/ReadPlanetEventsMcp.hpp"
#include "planet-event-navigation/fn/ApplyPlanetEventMapAction.hpp"
#include "planet-generation-inspector/fn/BuildSecularThermalDiagnosticsReading.hpp"
#include "planet-generation-inspector/schema/PlanetGenerationDiagnosticsReading.hpp"
#include "planet-session/fn/BuildProbedPlanetCell.hpp"
#include "planet-session/fn/PlanetSessionInputGuard.hpp"
#include "planet-session/fn/PlanetSessionTransitions.hpp"
#include "planet-session/fn/ResolvePlanetSessionStage.hpp"
#include "planet-session/schema/GenerationBenchmarkMetrics.hpp"
#include "planet-surface-astronomy/fn/ComputePlanetSkyObserverPosition.hpp"
#include "planet-surface-astronomy/fn/KeepGlobeCameraOutsideMoon.hpp"
#include "planet-surface-astronomy/fn/ObserveSurfaceSky.hpp"
#include "planet-surface-clock/fn/EvaluateSurfaceCooling.hpp"
#include "planet-surface-clock/service/SurfaceCoolingWorker.hpp"
#include "planet-surface-frame/fn/RenderPlanetSurfaceFrame.hpp"
#include "planet-surface-input/fn/HandlePlanetSurfaceInput.hpp"
#include "planet-surface-inspector/schema/PlanetSurfaceInspectorReading.hpp"
#include "planet-surface-lid-site/fn/PlaceExplorerAtLidDeformation.hpp"
#include "planet-surface-mcp/fn/BuildPlanetMcpState.hpp"
#include "planet-surface-navigation/fn/CenterSurfaceNavigation.hpp"
#include "planet-surface-navigation/fn/HandleSurfaceNavigation.hpp"
#include "planet-surface-teleport/service/SurfaceTeleport.hpp"
#include "planet-surface/service/PlanetSurfaceRenderer.hpp"
#include "planet-surface-map/fn/AttachSecularThermalLayers.hpp"
#include "planet-surface-map/fn/BuildPlanetSurfaceMap.hpp"
#include "planet-surface-map/fn/BuildProjectedPlanetSurfaceMap.hpp"
#include "post-impact-astronomy/fn/MakePostImpactOrbitConfiguration.hpp"
#include "post-impact-covered-melt/fn/ControlPostImpactCoveredMeltFlow.hpp"
#include "post-impact-initial-state/constant/PostImpactReference.hpp"
#include "post-impact-planet/fn/PostImpactPlanetGrid.hpp"
#include "regional-lid-events/fn/ReadRegionalLidEvents.hpp"
#include "regional-surface-relief/fn/BuildRegionalSurfaceRelief.hpp"
#include "secular-thermal/fn/InitializeSecularThermalPlanet.hpp"
#include "space-sky/fn/BuildPlanetSpaceSkyLayout.hpp"
#include "sphere/constant/PlanetaryGridResolution.hpp"
#include "sphere/fn/BuildVoronoiSphereGrid.hpp"
#include "surface-chunk-stream/constant/SurfaceChunkResolution.hpp"
#include "surface-chunk-stream/fn/UpdateSurfaceChunkStream.hpp"
#include "surface-destination/fn/SurfaceDestination.hpp"
#include "surface-eclipse-look/fn/LookTowardEclipse.hpp"
#include "surface-explorer/constant/SurfaceExplorerSettings.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-player-collision/service/SurfacePlayerCollision.hpp"
#include "time/fn/SimulationClockOperations.hpp"
#include "ui/service/DiagnosticHud.hpp"

#include <nlohmann/json.hpp>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <exception>
#include <limits>
#include <numbers>
#include <thread>
#include <utility>

namespace derivean::application {

namespace {

using namespace engine::surfaceExplorer;
using namespace simulation::time;
using namespace simulation::chronology;
using TimeAction = orbit::DesktopTimeControl::Action;
constexpr double radiusMeters = simulation::postImpact::surfaceRadiusMeters;

} // namespace

int runPlanetSurface(SDL_Window* window, PlanetLaunchMode launchMode, McpSession* mcp) try {
    auto viewport = input::readDesktopViewport(window);
    input::DesktopEventQueue events;
    if (!viewport || !events.initialize(window)) {
        std::fprintf(stderr, "[surface] Desktop initialization failed: %s\n", SDL_GetError());
        return 1;
    }
    render::device::GraphicsDevice graphicsDevice;
    render::world::PlanetSurfaceRenderer renderer;
    ui::DiagnosticHud inspector;
    SurfaceTeleport teleport;
    if (!graphicsDevice.initialize(window) || !renderer.initialize(graphicsDevice) || !teleport.initialize(graphicsDevice) ||
        !inspector.initialize(graphicsDevice, viewport->pixelWidth, viewport->pixelHeight,
                              input::computeWindowPixelDensity(*viewport), "ui/planet-surface.rml") ||
        !inspector.initializeImpactSeedControls() || !inspector.initializePlanetEventControls() ||
        !inspector.initializePlanetSurfaceInspector() || !inspector.initializePlanetLandingControls() ||
        !inspector.initializePlanetGridControls()) {
        std::fprintf(stderr, "[surface] Renderer initialization failed: %s\n", SDL_GetError());
        return 1;
    }

    std::uint64_t activeImpactSeed = simulation::postImpact::referenceImpactThermalSeed;
    auto initialPlanet = evaluateSurfaceCooling({{}, activeImpactSeed, std::nullopt});
    if (!initialPlanet) {
        std::fprintf(stderr, "[surface] Could not initialize the post-impact planet.\n");
        return 1;
    }
    auto explorer = buildSurfaceSpawn();
    SurfacePlayerCollision collision;
    SurfaceChunkStream stream{};
    PlanetSurfaceInput controls;
    SurfaceNavigation navigation{};
    SurfaceCoolingWorker coolingWorker;
    auto coolingReadings = *initialPlanet;
    auto conservationLedger = simulation::planetConservation::computePlanetConservationLedger(
        coolingReadings, simulation::postImpact::postImpactPlanetGrid());
    SurfaceRelief terrain{};
    terrain.regions = buildRegionalSurfaceRelief(coolingReadings, radiusMeters);
    const auto makeInitialSecularThermalState = [&](std::uint64_t seed) {
        simulation::secularThermal::SecularThermalConfiguration configuration{};
        configuration.impactSeed = seed;
        configuration.subdivisionLevel = simulation::sphere::standardPlanetarySubdivisionLevel;
        return simulation::secularThermal::initializeSecularThermalPlanet(configuration);
    };
    auto secularThermalState = makeInitialSecularThermalState(activeImpactSeed);
    std::uint64_t nextSurfaceMapRevision = 1U;
    const auto buildActiveSurfaceMap = [&](
        const simulation::postImpact::PostImpactPlanetCooling& readings,
        const RegionalSurfaceRelief& regionalRelief
    ) {
        const std::uint64_t revision = nextSurfaceMapRevision++;
        render::world::PlanetSurfaceMap builtMap{};
        if (navigation.globeSubdivisionLevel == simulation::sphere::coarsePostImpactSubdivisionLevel) {
            builtMap = render::world::buildPlanetSurfaceMap(readings, regionalRelief, revision);
        } else {
            auto targetGrid = simulation::sphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(
                navigation.globeSubdivisionLevel, radiusMeters);
            builtMap = render::world::buildProjectedPlanetSurfaceMap(std::move(targetGrid), readings, regionalRelief, revision);
        }
        render::world::attachSecularThermalLayers(secularThermalState, navigation.mapMode, builtMap);
        return builtMap;
    };
    auto surfaceMap = buildActiveSurfaceMap(coolingReadings, *terrain.regions);
    auto planetEvents = engine::planetEvent::readRegionalLidEvents(coolingReadings, *terrain.regions, radiusMeters);
    inspector.publishPlanetSize(coolingReadings);
    inspector.publishPostImpactPlanetOrigin(coolingReadings.origin);
    const auto publishCooling = [&](const simulation::postImpact::PostImpactPlanetCooling& readings, bool refreshPlanet) {
        const double previousGround = readSurfaceExplorerGroundElevationMeters(explorer, radiusMeters, &terrain);
        coolingReadings = readings;
        conservationLedger = simulation::planetConservation::computePlanetConservationLedger(
            coolingReadings, simulation::postImpact::postImpactPlanetGrid());
        terrain.regions = buildRegionalSurfaceRelief(coolingReadings, radiusMeters);
        if (refreshPlanet) {
            surfaceMap = buildActiveSurfaceMap(readings, *terrain.regions);
            inspector.publishPlanetSize(readings);
        }
        planetEvents = engine::planetEvent::readRegionalLidEvents(readings, *terrain.regions, radiusMeters);
        collision.invalidateTerrain();
        if (explorer.flying || explorer.altitudeMeters > 0.0) {
            const double ground = readSurfaceExplorerGroundElevationMeters(explorer, radiusMeters, &terrain);
            explorer.altitudeMeters = std::max(0.0, explorer.altitudeMeters + previousGround - ground);
            if (explorer.altitudeMeters == 0.0) explorer.radialVelocityMetersPerSecond = 0.0;
        }
    };
    SimulationClock confirmedClock{};
    SimulationClock targetClock{};
    SimulationClock requestedClock{};
    SimulationClock astronomyClock{};
    GenerationBenchmarkMetrics benchmark{};
    std::optional<std::chrono::steady_clock::time_point> activeGenerationStepStart;
    const bool automatedPlayerMcp = launchMode == PlanetLaunchMode::Player && mcp != nullptr;
    bool hasLanded = automatedPlayerMcp;
    auto orbitConfiguration = simulation::astronomy::makePostImpactOrbitConfiguration();
    orbitConfiguration.modernSolarCoronaDensityModel = simulation::astronomy::SolarCoronaDensityModel::PredictiveScienceEclipse2020;
    auto astronomy = simulation::astronomy::evaluatePlanetSkyAstronomy(orbitConfiguration, astronomyClock);
    const auto readSky = [&] {
        return observeSurfaceSky(astronomy,
            computePlanetSkyObserverPosition(explorer, terrain, navigation, radiusMeters), radiusMeters);
    };
    const auto synchronizeAstronomy = [&] {
        if (areSimulationClocksEqual(confirmedClock, astronomyClock)) return;
        const auto nextAstronomy = simulation::astronomy::evaluatePlanetSkyAstronomy(orbitConfiguration, confirmedClock);
        if (navigation.opened && !navigation.camera.orbitalFlatMapEnabled) {
            constexpr double revolutionRadians = 2.0 * std::numbers::pi;
            navigation.camera.orbitalAzimuthRadians = static_cast<float>(std::remainder(
                navigation.camera.orbitalAzimuthRadians + nextAstronomy.planet.wrappedSpinPhaseRadians -
                astronomy.planet.wrappedSpinPhaseRadians, revolutionRadians));
        }
        astronomy = nextAstronomy;
        astronomyClock = confirmedClock;
        if (navigation.opened) keepGlobeCameraOutsideMoon(navigation.camera, astronomy.moon, radiusMeters);
    };
    constexpr double liveRefreshSeconds = 0.25;
    bool runningClock = false;
    bool computing = false;
    bool failed = false;
    bool advancing = false;
    std::optional<simulation::postImpact::PostImpactMeltCoolingPlan> meltCoolingPlan;
    const auto requestCooling = [&](const SimulationClock& clock) {
        requestedClock = clock;
        computing = true;
        failed = false;
        if (!isPlanetGenerationComplete(confirmedClock)) {
            activeGenerationStepStart = std::chrono::steady_clock::now();
        }
        coolingWorker.request({
            clock,
            activeImpactSeed,
            meltCoolingPlan,
            true,
            simulation::sphere::standardPlanetarySubdivisionLevel,
        });
    };
    const auto requestNextAdvance = [&] {
        requestCooling(nextPlanetAdvancePublication(confirmedClock, targetClock));
    };
    const auto requestAdvance = [&](double seconds) -> const char* {
        if (computing || advancing) return "A step is already computing. Poll game_get_state.";
        if (isPlanetGenerationComplete(confirmedClock) && seconds > maximumLiveAdvanceSeconds) {
            return "Live fast-forward is limited to one Julian year per request.";
        }
        const auto next = planPlanetAdvance(confirmedClock, seconds);
        if (!next) return "This duration is too small to advance the current clock.";
        runningClock = false;
        targetClock = *next;
        advancing = true;
        requestNextAdvance();
        return nullptr;
    };
    const auto startPlayerGeneration = [&] {
        preparePlayerGenerationGlobe(window, *viewport, inspector, navigation, controls, teleport,
            explorer, astronomy.moon, radiusMeters, hasLanded);
        static_cast<void>(requestAdvance(planetGenerationEnd.epochSeconds));
    };
    const auto resetToOrigin = [&](bool refreshPlanet) {
        coolingWorker.discardPending();
        teleport.cancel();
        meltCoolingPlan.reset();
        benchmark = {};
        activeGenerationStepStart.reset();
        navigation.pickedSurfaceDirection.reset();
        navigation.lastClickPositionPixels.reset();
        navigation.landingConfirmedByAction = false;
        secularThermalState = makeInitialSecularThermalState(activeImpactSeed);
        publishCooling(*initialPlanet, refreshPlanet || coolingReadings.meltCooling.has_value());
        targetClock = confirmedClock = {};
        synchronizeAstronomy();
        runningClock = computing = failed = advancing = false;
        if (launchMode == PlanetLaunchMode::Player && !automatedPlayerMcp) {
            startPlayerGeneration();
        }
    };
    const auto applyTimeControl = [&](const orbit::DesktopTimeControl& timeControl) {
        switch (timeControl.action) {
            case TimeAction::Reset:
                resetToOrigin(!areSimulationClocksEqual(confirmedClock, {}));
                break;
            case TimeAction::Jump:
                static_cast<void>(requestAdvance(timeControl.durationSeconds));
                break;
            case TimeAction::Live:
            case TimeAction::Pause:
            case TimeAction::Stop:
                if (advancing) targetClock = computing ? requestedClock : confirmedClock;
                advancing = false;
                runningClock = timeControl.action == TimeAction::Live;
                break;
        }
    };
    const auto currentRegion = [&] {
        const auto direction = surfaceExplorerDirection(explorer, radiusMeters);
        return simulation::postImpact::locatePostImpactPlanetRegion({direction.x, direction.y, direction.z});
    };
    const auto currentSessionStage = [&] {
        return resolvePlanetSessionStage(
            launchMode, isPlanetGenerationComplete(confirmedClock), hasLanded, navigation.opened);
    };
    const auto currentProbedCell = [&](PlanetSessionStage sessionStage) {
        const bool usesGlobePick = navigation.opened && sessionStage != PlanetSessionStage::Generating;
        const glm::dvec3 probeDirection = usesGlobePick
            ? navigation.pickedSurfaceDirection.value_or(surfaceExplorerDirection(explorer, radiusMeters))
            : surfaceExplorerDirection(explorer, radiusMeters);
        const simulation::sphere::VoronoiSphereGrid* activeGrid =
            navigation.opened ? surfaceMap.grid.get() : nullptr;
        const std::span<const double> displayTemperatures = navigation.opened
            ? std::span<const double>(surfaceMap.temperature.values)
            : std::span<const double>{};
        return buildProbedPlanetCell(probeDirection, coolingReadings, *terrain.regions,
            confirmedClock, astronomy.planet, radiusMeters, activeGrid, displayTemperatures);
    };
    const auto applyCoveredMelt = [&](double massFraction, double releaseFraction) -> const char* {
        if (computing || advancing) return "Wait for the current planet step.";
        if (meltCoolingPlan) return "This timeline already contains a covered melt release.";
        const auto& layer = coolingReadings.coveredMeltLayer;
        if (!layer || layer->referencePressureDifferencePascals != 0.0) return "No eligible liquid layer under solid cover.";
        const auto release = simulation::postImpact::startPostImpactCoveredMeltFlow(*layer, massFraction);
        if (!release) return "The selected covered melt release is outside its physical range.";
        const auto next = releaseFraction == 0.0 ? std::optional{confirmedClock} :
            planPlanetAdvance(confirmedClock, release->durationSeconds * releaseFraction);
        if (!next) return "The covered melt duration cannot advance this clock.";
        meltCoolingPlan = simulation::postImpact::PostImpactMeltCoolingPlan{confirmedClock, massFraction};
        runningClock = false;
        targetClock = *next;
        requestCooling(targetClock);
        return nullptr;
    };
    const McpTools mcpTools{
        .minimumStepSeconds = 1.0e-6,
        .maximumStepSeconds = std::numeric_limits<double>::max(),
        .readingsDescription =
            "The planet reports failed if the cooling worker rejects a step. Planet radiated and absorbed joules are cumulative since impact. "
            "The temperature extremes cover the planet's regions. Player ground elevation is measured from the reference sphere, "
            "and player altitude from the local ground. Each lid contact reports its shear bands and the signed voxel step. "
            "Lid support work and energy are in joules across the whole rim. Lid transport reports the balanced substrate "
            "volume and mass exchange and the translated occupied columns after the rim closes. Melt cooling reads the "
            "accepted planetary pressure, cover displacement and energy accounts. Conservation ledger, geological eon, "
            "probed cell, secularThermal deep-interior balance, session stage, and wall-time benchmark metrics are exposed on every state poll. "
            "Generation stops at generationEndSeconds. Live fast-forward publishes intermediate samples and has a lower maximumAdvanceSeconds.",
        .readState = [&] {
            const auto& reportedTarget = advancing ? targetClock : computing ? requestedClock : confirmedClock;
            const PlanetSessionStage sessionStage = currentSessionStage();
            const auto probed = currentProbedCell(sessionStage);
            const auto secularReading = buildSecularThermalDiagnosticsReading(secularThermalState, probed.unitDirection);
            return buildPlanetMcpState({
                .coolingReadings = coolingReadings,
                .regionalRelief = *terrain.regions,
                .conservationLedger = conservationLedger,
                .astronomy = astronomy,
                .skyObservation = readSky(),
                .confirmedClock = confirmedClock,
                .reportedTargetClock = reportedTarget,
                .benchmark = benchmark,
                .probedCell = probed,
                .secularThermal = &secularReading,
                .launchMode = launchMode,
                .sessionStage = sessionStage,
                .activeImpactSeed = activeImpactSeed,
                .playerRegionIndex = currentRegion(),
                .playerGroundElevationMeters = readSurfaceExplorerGroundElevationMeters(explorer, radiusMeters, &terrain),
                .playerAltitudeMeters = explorer.altitudeMeters,
                .radiusMeters = radiusMeters,
                .runningClock = runningClock,
                .computing = computing || advancing,
                .failed = failed,
            });
        },
        .step = requestAdvance,
        .setRunning = [&](bool running) -> const char* {
            applyTimeControl({running ? TimeAction::Live : TimeAction::Pause});
            return nullptr;
        },
        .reset = [&] { applyTimeControl({TimeAction::Reset}); },
        .findPlanetEvents = [&](double minimumMeters, auto kind) {
            return readPlanetEventsMcp(planetEvents, activeImpactSeed, toTotalSeconds(confirmedClock), minimumMeters, kind);
        },
        .applyCoveredMelt = applyCoveredMelt,
    };
    const auto switchImpactSeed = [&](ImpactSeedStep step) {
        const auto nextSeed = step == ImpactSeedStep::Next ? activeImpactSeed + std::uint64_t{1} : activeImpactSeed - std::uint64_t{1};
        auto next = evaluateSurfaceCooling({{}, nextSeed, std::nullopt});
        if (!next) {
            std::fprintf(stderr, "[surface] Could not initialize the selected impact seed.\n");
            return;
        }
        activeImpactSeed = nextSeed;
        initialPlanet = std::move(next);
        inspector.publishPostImpactPlanetOrigin(initialPlanet->origin);
        resetToOrigin(true);
    };

    std::jthread highDetailGridPrewarmThread;
    if (launchMode == PlanetLaunchMode::GenerationInspector) {
        const float aspectRatio = input::computeDrawableAspectRatio(viewport->pixelWidth, viewport->pixelHeight);
        navigation.opened = true;
        navigation.mapMode = engine::camera::OrbitalDiagnosticOverlayMode::ThermalState;
        navigation.globeSubdivisionLevel = simulation::sphere::standardPlanetarySubdivisionLevel;
        navigation.showRegionGrid = true;
        navigation.showVectorOverlay = true;
        navigation.showEdgeOverlay = true;
        surfaceMap = buildActiveSurfaceMap(coolingReadings, *terrain.regions);
        highDetailGridPrewarmThread = std::jthread([] {
            static_cast<void>(simulation::sphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(
                simulation::sphere::highDetailPlanetarySubdivisionLevel, radiusMeters));
        });
        centerSurfaceNavigationOn(navigation.camera, surfaceExplorerDirection(explorer, radiusMeters), aspectRatio);
        keepGlobeCameraOutsideMoon(navigation.camera, astronomy.moon, radiusMeters);
        if (!inspector.planetSurfaceInspectorVisible()) inspector.togglePlanetSurfaceInspector();
    } else if (!automatedPlayerMcp) {
        startPlayerGeneration();
    }

    const double chartHorizonMeters = outerSurfaceChartExtentMeters - reanchorDistanceMeters - surfaceStreamAnchorStepMeters;
    const double maximumAltitudeMeters = std::hypot(radiusMeters, chartHorizonMeters) - radiusMeters - eyeHeightMeters;
    auto previousFrame = SDL_GetTicksNS();
    while (controls.running) {
        const auto now = SDL_GetTicksNS();
        const double realSeconds = static_cast<double>(now - previousFrame) / static_cast<double>(SDL_NS_PER_SECOND);
        previousFrame = now;
        navigation.sessionStage = currentSessionStage();
        SDL_Event event{};
        while (events.poll(event)) {
            navigation.sessionStage = currentSessionStage();
            if (event.type == SDL_EVENT_WINDOW_PIXEL_SIZE_CHANGED || event.type == SDL_EVENT_WINDOW_RESIZED ||
                event.type == SDL_EVENT_WINDOW_DISPLAY_SCALE_CHANGED) {
                teleport.cancel();
                if (const auto resized = input::readDesktopViewport(window)) {
                    viewport = resized;
                    inspector.resizeViewport(resized->pixelWidth, resized->pixelHeight, input::computeWindowPixelDensity(*resized));
                }
            }
            if (event.type == SDL_EVENT_KEY_DOWN && event.key.key == SDLK_E && !event.key.repeat && !navigation.opened) {
                if (lookTowardEclipse(explorer, readSky(), radiusMeters)) teleport.cancel();
                continue;
            }
            if (event.type == SDL_EVENT_KEY_DOWN && event.key.key == SDLK_J && !event.key.repeat && !navigation.opened) {
                if (placeExplorerAtLidDeformation(explorer, terrain, radiusMeters)) teleport.cancel();
                continue;
            }
            if (event.type == SDL_EVENT_KEY_DOWN && event.key.key == SDLK_0 && !event.key.repeat &&
                navigation.sessionStage != PlanetSessionStage::Generating &&
                navigation.sessionStage != PlanetSessionStage::ChooseLanding) {
                applyTimeControl({runningClock || advancing ? TimeAction::Pause : TimeAction::Live});
                continue;
            }
            if (handleSurfaceNavigation(event, window, *viewport, inspector, navigation, controls, explorer, radiusMeters)) {
                if (navigation.opened) keepGlobeCameraOutsideMoon(navigation.camera, astronomy.moon, radiusMeters);
                if (navigation.opened || !controls.lookCaptured) teleport.cancel();
                if (std::exchange(navigation.landingConfirmedByAction, false) &&
                    (navigation.sessionStage == PlanetSessionStage::ChooseLanding ||
                     navigation.sessionStage == PlanetSessionStage::GenerationInspector)) {
                    confirmPlanetLandingAtSite(window, inspector, navigation, controls, teleport, explorer, radiusMeters, hasLanded);
                }
                continue;
            }
            if (isKeyBlockedByGlobeLock(event, navigation.sessionStage, navigation.opened, failed)) {
                continue;
            }
            const auto timeControl = handlePlanetSurfaceInput(event, window, inspector, explorer, controls);
            if (inspector.takeRetryGenerationRequested() && navigation.sessionStage == PlanetSessionStage::Generating) {
                resetToOrigin(true);
                continue;
            }
            if (inspector.takeLandingConfirmationRequested() &&
                (navigation.sessionStage == PlanetSessionStage::ChooseLanding ||
                 navigation.sessionStage == PlanetSessionStage::GenerationInspector)) {
                confirmPlanetLandingAtSite(window, inspector, navigation, controls, teleport, explorer, radiusMeters, hasLanded);
                continue;
            }
            if (const auto visible = inspector.takePlanetSurfaceInspectorVisibilityChange()) {
                if (*visible && controls.lookCaptured) {
                    controls.recaptureAfterInspection = true;
                    controls.lookCaptured = false;
                    controls.jump = false;
                    SDL_SetWindowRelativeMouseMode(window, false);
                } else if (!*visible && std::exchange(controls.recaptureAfterInspection, false) && !navigation.opened) {
                    controls.lookCaptured = SDL_SetWindowRelativeMouseMode(window, true);
                }
            }
            if (const auto action = inspector.takePlanetEventMapAction(); action &&
                applyPlanetEventMapAction(*action, planetEvents, window, navigation, controls, explorer, terrain,
                    radiusMeters, input::computeDrawableAspectRatio(viewport->pixelWidth, viewport->pixelHeight))) {
                if (!navigation.opened && navigation.sessionStage == PlanetSessionStage::ChooseLanding) {
                    hasLanded = true;
                    closeInspectorQuietly(inspector);
                }
                if (navigation.opened) keepGlobeCameraOutsideMoon(navigation.camera, astronomy.moon, radiusMeters);
                teleport.cancel();
            }
            if (!controls.lookCaptured) teleport.cancel();
            if (std::exchange(controls.teleportRequested, false)) teleport.request();
            if (const auto mode = inspector.consumePendingOrbitalDiagnosticOverlayMode()) {
                if (*mode != navigation.mapMode) {
                    navigation.mapMode = *mode;
                    render::world::refreshPlanetSurfaceMapGradientOverlays(navigation.mapMode, surfaceMap);
                    surfaceMap.visualRevision = nextSurfaceMapRevision++;
                }
            }
            if (const auto gridAction = inspector.takePlanetGridControlAction();
                gridAction && launchMode == PlanetLaunchMode::GenerationInspector) {
                if (gridAction->targetSubdivisionLevel &&
                    *gridAction->targetSubdivisionLevel != navigation.globeSubdivisionLevel) {
                    navigation.globeSubdivisionLevel = *gridAction->targetSubdivisionLevel;
                    surfaceMap = buildActiveSurfaceMap(coolingReadings, *terrain.regions);
                }
                if (gridAction->toggleVoronoiGrid) navigation.showRegionGrid = !navigation.showRegionGrid;
                if (gridAction->toggleVectorOverlay) navigation.showVectorOverlay = !navigation.showVectorOverlay;
                if (gridAction->toggleEdgeOverlay) navigation.showEdgeOverlay = !navigation.showEdgeOverlay;
            }
            if (const auto step = inspector.takeImpactSeedStep()) {
                switchImpactSeed(*step);
                continue;
            }
            const bool allowTimeControl =
                (navigation.sessionStage != PlanetSessionStage::Generating &&
                 navigation.sessionStage != PlanetSessionStage::ChooseLanding) ||
                (navigation.sessionStage == PlanetSessionStage::Generating && failed &&
                 timeControl && timeControl->action == TimeAction::Reset);
            if (timeControl && allowTimeControl) {
                applyTimeControl(*timeControl);
            }
        }
        if (!controls.running) break;

        if (const auto result = coolingWorker.takeReady()) {
            computing = false;
            activeGenerationStepStart.reset();
            if (result->cooling && result->secularThermal) {
                const bool wasGenerationComplete = isPlanetGenerationComplete(confirmedClock);
                const bool enteringLivePlay = !wasGenerationComplete && isPlanetGenerationComplete(result->clock);
                benchmark.lastStepWallMilliseconds = result->computeWallMilliseconds;
                ++benchmark.completedStepCount;
                if (!wasGenerationComplete) {
                    benchmark.cumulativeGenerationWallMilliseconds += result->computeWallMilliseconds;
                }
                secularThermalState = std::move(*result->secularThermal);
                publishCooling(*result->cooling, toTotalSeconds(result->clock) != toTotalSeconds(confirmedClock) ||
                    result->cooling->meltCooling != coolingReadings.meltCooling);
                confirmedClock = result->clock;
                if (enteringLivePlay) {
                    targetClock = confirmedClock;
                    runningClock = false;
                }
                if (advancing && areSimulationClocksEqual(confirmedClock, targetClock)) advancing = false;
                synchronizeAstronomy();
            } else {
                failed = true;
                if (!coolingReadings.meltCooling) meltCoolingPlan.reset();
                runningClock = advancing = false;
                targetClock = confirmedClock;
                std::fprintf(stderr, "[surface] Cooling failed at %.17g seconds.\n", toTotalSeconds(result->clock));
            }
        }
        if (mcp && !mcp->poll(mcpTools)) break;
        if (advancing && !computing) {
            requestNextAdvance();
        } else if (runningClock) {
            targetClock = advanceSimulationClock(targetClock, realSeconds);
            if (!isPlanetGenerationComplete(confirmedClock) &&
                compareSimulationClocks(targetClock, planetGenerationEnd) >= 0) {
                targetClock = planetGenerationEnd;
            }
            if (!computing && (computeSimulationClockDifferenceSeconds(targetClock, confirmedClock) >= liveRefreshSeconds ||
                (!isPlanetGenerationComplete(confirmedClock) && areSimulationClocksEqual(targetClock, planetGenerationEnd)))) {
                requestCooling(targetClock);
            }
        }

        const PlanetSessionStage sessionStage = currentSessionStage();
        navigation.sessionStage = sessionStage;
        teleport.applyCompleted(explorer, radiusMeters);
        if (!navigation.opened) {
            advanceSurfaceExplorer(collision, explorer, readPlanetSurfaceMotion(controls), radiusMeters,
                                   simulation::postImpact::surfaceGravityMetersPerSecondSquared,
                                   maximumAltitudeMeters, std::min(realSeconds, 0.1), &terrain);
            updateSurfaceChunkStream(stream, explorer.chartMeters);
        }
        inspector.updateTelemetry({
            .isSimulationPaused = !runningClock,
            .worldElapsedSimulationClock = confirmedClock,
        });
        const auto playerDirection = surfaceExplorerDirection(explorer, radiusMeters);
        const auto playerCoordinates = simulation::sphere::computeGeographicCoordinatesDegrees(
            {playerDirection.x, playerDirection.y, playerDirection.z});
        const auto sky = readSky();
        const auto skyLayout = render::world::buildPlanetSpaceSkyLayout(astronomy, sky.moon, sky.solarEclipse,
            sky.lunarEclipse, radiusMeters);
        const auto probedCell = currentProbedCell(sessionStage);
        inspector.publishSurfaceSolarClock(confirmedClock, playerCoordinates.longitudeDegrees, astronomy.planet);
        inspector.publishSurfaceMoon(sky.moon);
        inspector.publishSurfaceEclipse(sky, !navigation.opened);
        const auto region = currentRegion();
        const double localTemperature = coolingReadings.surfaceTemperaturesKelvin[region];
        const bool showMapInterface = navigation.opened && sessionStage != PlanetSessionStage::Generating;
        inspector.publishPlanetMap(showMapInterface, navigation.mapMode, surfaceMap,
            probedCell.gridCellIndex, probedCell.regionIndex,
            launchMode == PlanetLaunchMode::GenerationInspector);
        inspector.publishPlanetGridControls(
            showMapInterface && launchMode == PlanetLaunchMode::GenerationInspector,
            navigation.globeSubdivisionLevel,
            surfaceMap.grid != nullptr ? surfaceMap.grid->totalCellCount : 0U,
            surfaceMap.grid != nullptr ? surfaceMap.grid->edges.size() : 0U,
            navigation.showRegionGrid,
            navigation.showVectorOverlay,
            navigation.showEdgeOverlay
        );
        inspector.publishPlanetEvents(showMapInterface, navigation.camera, planetEvents, realSeconds);
        inspector.publishPlanetSurfaceOverlay(navigation.opened, controls.lookCaptured, runningClock,
            computing || advancing, failed, isPlanetGenerationComplete(confirmedClock),
            advancing && isPlanetGenerationComplete(confirmedClock) ? computeSimulationClockDifferenceSeconds(targetClock, confirmedClock) : 0.0,
            sessionStage, launchMode);
        GenerationBenchmarkMetrics liveBenchmark = benchmark;
        if (activeGenerationStepStart && computing && !isPlanetGenerationComplete(confirmedClock)) {
            liveBenchmark.cumulativeGenerationWallMilliseconds +=
                std::chrono::duration<double, std::milli>(
                    std::chrono::steady_clock::now() - *activeGenerationStepStart).count();
        }
        inspector.publishPlanetGenerationDiagnostics({
            .launchMode = launchMode,
            .sessionStage = sessionStage,
            .geologicalEon = classifyGeologicalEon(confirmedClock),
            .elapsedYears = toTotalSeconds(confirmedClock) / secondsPerJulianYear,
            .generationProgressFraction = computePlanetGenerationProgressFraction(confirmedClock),
            .impactSeed = activeImpactSeed,
            .navigationOpen = navigation.opened,
            .computing = computing || advancing,
            .failed = failed,
            .conservationLedger = conservationLedger,
            .benchmark = liveBenchmark,
            .probedCell = probedCell,
            .secularThermal = buildSecularThermalDiagnosticsReading(secularThermalState, probedCell.unitDirection),
        });
        if (inspector.planetSurfaceInspectorVisible()) {
            inspector.publishPlanetSurfaceReadings({
                .playerDirection = playerDirection,
                .regionIndex = region,
                .regionalTemperatureKelvin = localTemperature,
                .regionalSolidDepthMeters = coolingReadings.surfaceContraction[region].solidDepthMeters,
                .groundElevationMeters = readSurfaceExplorerGroundElevationMeters(explorer, radiusMeters, &terrain),
                .altitudeMeters = explorer.altitudeMeters,
                .verticalMetersPerSecond = explorer.radialVelocityMetersPerSecond,
                .cruiseMetersPerSecond = controls.cruiseMetersPerSecond,
                .flying = explorer.flying,
                .visibleSurfaceChunks = navigation.opened ? std::nullopt : std::optional{renderer.visibleChunkCount()},
            });
        }
        if (!renderSurfaceFrame(window, graphicsDevice, renderer, inspector, explorer, stream, navigation,
                static_cast<float>(localTemperature), terrain, surfaceMap, controls, teleport, skyLayout)) {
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
