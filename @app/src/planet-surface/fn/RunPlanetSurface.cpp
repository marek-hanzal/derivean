// 513 lines. The surface loop coordinates native input and publishes the clock, sky, terrain and collision from one accepted snapshot.
#include "planet-surface/fn/RunPlanetSurface.hpp"
#include "planet-surface-site/fn/BuildSurfaceSpawn.hpp"

#include "astronomy/fn/PlanetaryAstronomy.hpp"
#include "planet-calendar/fn/ReadPlanetCalendarDate.hpp"
#include "planet-chronology/fn/PlanPlanetAdvance.hpp"
#include "post-impact-astronomy/fn/MakePostImpactOrbitConfiguration.hpp"
#include "astronomy/schema/PlanetSkyAstronomyState.hpp"
#include "astronomy/type/PlanetaryOrbitConfiguration.hpp"
#include "device/service/GraphicsDevice.hpp"
#include "eclipse-hud/constant/EclipseNames.hpp"
#include "geography/fn/GeographicCoordinates.hpp"
#include "lunar-hud/constant/LunarPhaseNames.hpp"
#include "mcp/service/McpSession.hpp"
#include "mcp/type/McpTools.hpp"
#include "orbit/time/constant/DesktopTimeJumpPresets.hpp"
#include "planet-event-mcp/fn/ReadPlanetEventsMcp.hpp"
#include "planet-event-navigation/fn/ApplyPlanetEventMapAction.hpp"
#include "planet-melt-transfer-mcp/fn/ReadPlanetMeltTransferMcp.hpp"
#include "planet-surface-mcp/fn/ReadPlanetSurfaceMcp.hpp"
#include "input/service/DesktopEventQueue.hpp"
#include "input/viewport/fn/DesktopViewportMetrics.hpp"
#include "planet-surface-astronomy/fn/ComputePlanetSkyObserverPosition.hpp"
#include "planet-surface-astronomy/fn/KeepGlobeCameraOutsideMoon.hpp"
#include "planet-surface-astronomy/fn/ObserveSurfaceSky.hpp"
#include "planet-surface-clock/fn/EvaluateSurfaceCooling.hpp"
#include "planet-surface-clock/service/SurfaceCoolingWorker.hpp"
#include "planet-surface-drop/fn/PlaceSurfaceLedge.hpp"
#include "planet-surface-frame/fn/RenderPlanetSurfaceFrame.hpp"
#include "planet-surface-heating/fn/BuildSurfaceHeatingPatch.hpp"
#include "planet-surface-input/fn/HandlePlanetSurfaceInput.hpp"
#include "planet-surface-inspector/schema/PlanetSurfaceInspectorReading.hpp"
#include "planet-surface-lid-site/fn/PlaceExplorerAtLidDeformation.hpp"
#include "planet-surface-navigation/fn/HandleSurfaceNavigation.hpp"
#include "planet-surface-shear/fn/AdvanceSurfaceShearTrial.hpp"
#include "planet-surface-strip/fn/PlaceSurfaceStrip.hpp"
#include "planet-surface-teleport/service/SurfaceTeleport.hpp"
#include "planet-surface/service/PlanetSurfaceRenderer.hpp"
#include "planet-surface-map/fn/BuildPlanetSurfaceMap.hpp"
#include "post-impact-initial-state/constant/PostImpactReference.hpp"
#include "post-impact-melt-transfer/fn/BuildPostImpactMeltTransferGeometry.hpp"
#include "post-impact-planet/fn/PostImpactPlanetGrid.hpp"
#include "regional-lid-events/fn/ReadRegionalLidEvents.hpp"
#include "space-sky/fn/BuildPlanetSpaceSkyLayout.hpp"
#include "surface-chunk-stream/constant/SurfaceChunkResolution.hpp"
#include "surface-chunk-stream/fn/UpdateSurfaceChunkStream.hpp"
#include "surface-destination/fn/SurfaceDestination.hpp"
#include "surface-eclipse-look/fn/LookTowardEclipse.hpp"
#include "surface-explorer/constant/SurfaceExplorerSettings.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-player-collision/service/SurfacePlayerCollision.hpp"
#include "time/fn/SimulationClockOperations.hpp"
#include "ui/service/DiagnosticHud.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <exception>
#include <numbers>
#include <limits>
#include <utility>

namespace derivean::application {

namespace {

using namespace engine::surfaceExplorer;
using namespace simulation::time;
using namespace simulation::chronology;
using TimeAction = orbit::DesktopTimeControl::Action;
using simulation::postImpact::MantleConvection;
constexpr double radiusMeters = simulation::postImpact::surfaceRadiusMeters;

} // namespace

int runPlanetSurface(SDL_Window* window, McpSession* mcp) try {
    auto viewport = input::readDesktopViewport(window);
    input::DesktopEventQueue events;
    if (!viewport || !events.initialize(window)) {
        std::fprintf(stderr, "[surface] Desktop initialization failed: %s\n", SDL_GetError());
        return 1;
    }
    render::device::GraphicsDevice graphicsDevice;
    render::world::PlanetSurfaceRenderer renderer;
    const auto meltGeometry = simulation::postImpact::buildPostImpactMeltTransferGeometry();
    if (!meltGeometry) {
        std::fprintf(stderr, "[surface] Could not initialize the year-zero melt transfer geometry.\n");
        return 1;
    }
    simulation::postImpact::PostImpactMeltTransferTrial meltTrial{*meltGeometry};
    std::optional<simulation::postImpact::PostImpactCoveredMeltFlow> coveredMeltFlow;
    ui::DiagnosticHud inspector;
    SurfaceTeleport teleport;
    if (!graphicsDevice.initialize(window) || !renderer.initialize(graphicsDevice) || !teleport.initialize(graphicsDevice) ||
        !inspector.initialize(graphicsDevice, viewport->pixelWidth, viewport->pixelHeight,
                               input::computeWindowPixelDensity(*viewport), "ui/planet-surface.rml") ||
        !inspector.initializeSurfaceHeatingControls() || !inspector.initializeSurfaceShearControls() ||
        !inspector.initializeImpactSeedControls() || !inspector.initializePlanetEventControls() ||
        !inspector.initializePlanetSurfaceInspector() || !inspector.initializePlanetMeltTransferControls(meltTrial) ||
        !inspector.initializePlanetCoveredMeltControls(coveredMeltFlow)) {
        std::fprintf(stderr, "[surface] Renderer initialization failed: %s\n", SDL_GetError());
        return 1;
    }

    std::uint64_t activeImpactSeed = simulation::postImpact::referenceImpactThermalSeed;
    auto initialPlanet = evaluateSurfaceCooling({{}, MantleConvection::Enabled, true, activeImpactSeed});
    if (!initialPlanet || !initialPlanet->planet) {
        std::fprintf(stderr, "[surface] Could not initialize the post-impact planet.\n");
        return 1;
    }
    const auto heatingSite = buildSurfaceSpawn();
    auto explorer = heatingSite;
    SurfacePlayerCollision collision;
    SurfaceChunkStream stream{};
    PlanetSurfaceInput controls;
    SurfaceNavigation navigation{};
    SurfaceCoolingWorker coolingWorker;
    auto coolingReadings = *initialPlanet;
    auto heatingPatch = buildSurfaceHeatingPatch(heatingSite, coolingReadings);
    auto surfaceMap = render::world::buildPlanetSurfaceMap(*coolingReadings.planet, *heatingPatch.relief.regions);
    auto planetEvents = engine::planetEvent::readRegionalLidEvents(*coolingReadings.planet, *heatingPatch.relief.regions, radiusMeters);
    auto shearTrial = makeSurfaceShearTrial(coolingReadings.patch.centerLidBond.fractureAgeSeconds);
    inspector.publishSurfaceShear(shearTrial);
    inspector.publishSurfaceLedge(coolingReadings.ledge);
    // Stand just south of the interior rim, looking into the center footprint.
    explorer.chartMeters.y = 0.5 * readSurfaceFootprintWidthMeters(heatingPatch.relief) + 4.0;
    explorer.yawRadians = 0.0;
    inspector.publishSurfaceHeating(coolingReadings, heatingPatch.relief);
    inspector.publishPlanetSize(*coolingReadings.planet);
    inspector.publishPlanetMeltConnection(*coolingReadings.planet);
    inspector.publishPostImpactPlanetOrigin(coolingReadings.planet->origin);
    const auto publishCooling = [&](const SurfaceCoolingReadings& readings, bool refreshPlanet) {
        const double previousGround = readSurfaceExplorerGroundElevationMeters(explorer, radiusMeters, &heatingPatch.relief);
        coolingReadings = readings;
        inspector.publishPlanetMeltConnection(*readings.planet);
        heatingPatch = buildSurfaceHeatingPatch(heatingSite, coolingReadings);
        if (refreshPlanet) {
            inspector.planetCoveredMeltControls().setLayer(readings.planet->coveredMeltLayer, readings.planet->meltCooling);
            surfaceMap = render::world::buildPlanetSurfaceMap(*readings.planet, *heatingPatch.relief.regions);
            inspector.publishPlanetSize(*readings.planet);
        }
        planetEvents = engine::planetEvent::readRegionalLidEvents(*readings.planet, *heatingPatch.relief.regions, radiusMeters);
        if (shearTrial.fractureAgeSeconds != readings.patch.centerLidBond.fractureAgeSeconds) {
            shearTrial = makeSurfaceShearTrial(readings.patch.centerLidBond.fractureAgeSeconds);
            inspector.publishSurfaceShear(shearTrial);
        }
        placeSurfaceShearTrial(shearTrial, heatingPatch.relief);
        placeSurfaceLedge(readings.ledge, heatingPatch.relief);
        placeSurfaceStrip(readings.strip, heatingPatch.relief);
        collision.invalidateTerrain();
        inspector.publishSurfaceLedge(readings.ledge);
        if (explorer.flying || explorer.altitudeMeters > 0.0) {
            const double ground = readSurfaceExplorerGroundElevationMeters(explorer, radiusMeters, &heatingPatch.relief);
            explorer.altitudeMeters = std::max(0.0, explorer.altitudeMeters + previousGround - ground);
            if (explorer.altitudeMeters == 0.0) explorer.radialVelocityMetersPerSecond = 0.0;
        }
        inspector.publishSurfaceHeating(coolingReadings, heatingPatch.relief);
    };
    auto requestedCenterConvection = MantleConvection::Enabled;
    SimulationClock confirmedClock{};
    SimulationClock targetClock{};
    SimulationClock requestedClock{};
    SimulationClock astronomyClock{};
    auto orbitConfiguration = simulation::astronomy::makePostImpactOrbitConfiguration();
    orbitConfiguration.modernSolarCoronaDensityModel = simulation::astronomy::SolarCoronaDensityModel::PredictiveScienceEclipse2020;
    auto astronomy = simulation::astronomy::evaluatePlanetSkyAstronomy(orbitConfiguration, astronomyClock);
    const auto readSky = [&] {
        return observeSurfaceSky(astronomy,
            computePlanetSkyObserverPosition(explorer, heatingPatch.relief, navigation, radiusMeters), radiusMeters);
    };
    const auto synchronizeAstronomy = [&] {
        if (areSimulationClocksEqual(confirmedClock, astronomyClock)) return;
        const auto nextAstronomy = simulation::astronomy::evaluatePlanetSkyAstronomy(orbitConfiguration, confirmedClock);
        if (navigation.opened && !navigation.camera.orbitalFlatMapEnabled) {
            // In planet-fixed coordinates an inertially stationary camera turns west as the planet spins.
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
        coolingWorker.request({clock, requestedCenterConvection, true, activeImpactSeed, meltCoolingPlan});
    };
    const auto requestNextAdvance = [&] {
        requestCooling(nextPlanetAdvancePublication(confirmedClock, targetClock));
    };
    const auto resetToOrigin = [&](bool refreshPlanet) {
        coolingWorker.discardPending();
        meltCoolingPlan.reset();
        auto resetReadings = *initialPlanet;
        resetReadings.centerConvection = requestedCenterConvection;
        publishCooling(resetReadings, refreshPlanet);
        targetClock = confirmedClock = {};
        synchronizeAstronomy();
        runningClock = computing = failed = advancing = false;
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
                // Finishing the in-flight sample preserves the last accepted snapshot. Drop the rest of the warp.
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
    const auto applyCoveredMelt = [&]() -> const char* {
        if (computing || advancing) return "Wait for the current planet step.";
        if (meltCoolingPlan) return "This timeline already contains a covered melt release.";
        if (!coveredMeltFlow || coveredMeltFlow->preparedFirstCellMassFraction == 0.0 ||
            coveredMeltFlow->layer.referencePressureDifferencePascals != 0.0) return "Prepare a load on the current liquid layer.";
        const auto next = planPlanetAdvance(confirmedClock, coveredMeltFlow->durationSeconds);
        if (!next) return "The covered melt duration cannot advance this clock.";
        meltCoolingPlan = simulation::postImpact::PostImpactMeltCoolingPlan{confirmedClock,
            coveredMeltFlow->preparedFirstCellMassFraction};
        runningClock = false;
        targetClock = *next;
        requestCooling(targetClock);
        return nullptr;
    };
    inspector.planetCoveredMeltControls().setApply(applyCoveredMelt);
    const McpTools mcpTools{
        .minimumStepSeconds = 1.0e-6,
        .maximumStepSeconds = std::numeric_limits<double>::max(),
        .readingsDescription =
            "The planet reports failed if the cooling worker rejects a step. Planet radiated and absorbed joules are cumulative since impact. "
            "The temperature extremes cover the planet's regions. Player ground elevation is measured from the reference sphere, "
            "and player altitude from the local ground. Each lid contact reports its shear bands and the signed voxel step. "
            "Lid support work and energy are in joules across the whole rim. Lid transport reports the balanced substrate "
            "volume and mass exchange and the translated occupied columns after the rim closes. Melt transfer reports the controlled "
            "year-zero comparison with its independent clock. Melt connection reads the planet's active phase law and compares "
            "the alternative law at the same stored enthalpy. Lunar readings use the active observer. "
            "Covered melt flow reports seconds since release on the captured layer. "
            "Generation stops at generationEndSeconds. Live fast-forward publishes intermediate samples and has a lower maximumAdvanceSeconds.",
        .readState = [&] {
            auto physics = readPlanetSurfaceMcp(*coolingReadings.planet, activeImpactSeed, currentRegion(),
                readSurfaceExplorerGroundElevationMeters(explorer, radiusMeters, &heatingPatch.relief), explorer.altitudeMeters,
                *heatingPatch.relief.regions, radiusMeters);
            physics["meltTransfer"] = readPlanetMeltTransferMcp(meltTrial);
            physics["coveredMeltFlow"] = coveredMeltFlow ? readPlanetCoveredMeltMcp(*coveredMeltFlow) : nlohmann::json(nullptr);
            const auto& reportedTarget = advancing ? targetClock : computing ? requestedClock : confirmedClock;
            const auto calendar = readPlanetCalendarDate(confirmedClock);
            const auto sky = readSky();
            const auto& moon = sky.moon;
            return nlohmann::json{
                {"scene", "planet_surface"},
                {"status", failed ? "failed" : (computing || advancing) ? "computing" : "ready"},
                {"phase", calendar ? "live" : "generation"},
                {"generationEndSeconds", planetGenerationEnd.epochSeconds},
                {"maximumAdvanceSeconds", calendar ? maximumLiveAdvanceSeconds : std::numeric_limits<double>::max()},
                {"calendar", calendar ? nlohmann::json{{"year", calendar->year}, {"month", calendar->month},
                    {"day", calendar->dayOfMonth}, {"secondOfDay", calendar->secondOfDay}} : nlohmann::json(nullptr)},
                {"running", runningClock},
                {"elapsedSeconds", toTotalSeconds(confirmedClock)},
                {"targetSeconds", toTotalSeconds(reportedTarget)},
                {"elapsedClock", {{"epochSeconds", confirmedClock.epochSeconds}, {"localSeconds", confirmedClock.localSeconds}}},
                {"targetClock", {{"epochSeconds", reportedTarget.epochSeconds}, {"localSeconds", reportedTarget.localSeconds}}},
                {"sun", {{"declinationRadians", astronomy.planet.solarDeclinationRadians},
                    {"irradianceWattsPerSquareMeter", astronomy.planet.solarConstantWattsPerSquareMeter},
                    {"directionUnit", {astronomy.planet.sunDirectionUnit.coordinateX, astronomy.planet.sunDirectionUnit.coordinateY,
                        astronomy.planet.sunDirectionUnit.coordinateZ}}}},
                {"moon", {{"phase", ui::nameOfLunarPhase(moon.phase)}, {"illuminatedFraction", moon.illuminatedFraction},
                    {"distanceMeters", moon.distanceMeters}, {"angularRadiusRadians", moon.angularRadiusRadians},
                    {"directionUnit", {moon.directionUnit.coordinateX, moon.directionUnit.coordinateY, moon.directionUnit.coordinateZ}}}},
                {"eclipse", {{"solarKind", ui::nameOfSolarEclipse(sky.solarEclipse.kind)},
                    {"obscuredSolarDiscFraction", sky.solarEclipse.obscuredSolarDiscFraction},
                    {"solarAngularRadiusRadians", sky.solarEclipse.solarAngularRadiusRadians},
                    {"lunarKind", ui::nameOfLunarEclipse(sky.lunarEclipse)}, {"moonAboveHorizon", sky.moonAboveHorizon}}},
                {"physics", std::move(physics)},
            };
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
        .resetMeltTransfer = [&](bool raised) { return inspector.planetMeltTransferControls().reset(raised); },
        .advanceMeltTransfer = [&](double seconds) { return inspector.planetMeltTransferControls().advance(seconds); },
        .resetCoveredMelt = [&](double fraction) { return inspector.planetCoveredMeltControls().reset(fraction); },
        .advanceCoveredMelt = [&](double seconds) { return inspector.planetCoveredMeltControls().advance(seconds); },
        .applyCoveredMelt = applyCoveredMelt,
    };
    const auto switchImpactSeed = [&](ImpactSeedStep step) {
        const auto nextSeed = step == ImpactSeedStep::Next ? activeImpactSeed + std::uint64_t{1} : activeImpactSeed - std::uint64_t{1};
        auto next = evaluateSurfaceCooling({{}, requestedCenterConvection, true, nextSeed});
        if (!next || !next->planet) {
            std::fprintf(stderr, "[surface] Could not initialize the selected impact seed.\n");
            return;
        }
        activeImpactSeed = nextSeed;
        initialPlanet = std::move(next);
        inspector.publishPostImpactPlanetOrigin(initialPlanet->planet->origin);
        resetToOrigin(true);
    };
    // Keep the entire geometric horizon inside the streamed chart, even just before reanchoring.
    const double chartHorizonMeters = outerSurfaceChartExtentMeters - reanchorDistanceMeters - surfaceStreamAnchorStepMeters;
    const double maximumAltitudeMeters = std::hypot(radiusMeters, chartHorizonMeters) - radiusMeters - eyeHeightMeters;
    auto previousFrame = SDL_GetTicksNS();
    while (controls.running) {
        const auto now = SDL_GetTicksNS();
        const double realSeconds = static_cast<double>(now - previousFrame) / static_cast<double>(SDL_NS_PER_SECOND);
        previousFrame = now;
        SDL_Event event{};
        while (events.poll(event)) {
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
                if (placeExplorerAtLidDeformation(explorer, heatingPatch.relief, radiusMeters)) teleport.cancel();
                continue;
            }
            if (event.type == SDL_EVENT_KEY_DOWN && event.key.key == SDLK_C && !event.key.repeat && !navigation.opened) {
                if (!computing && !advancing) {
                    requestedCenterConvection = requestedCenterConvection == MantleConvection::Enabled ?
                        MantleConvection::Disabled : MantleConvection::Enabled;
                    requestCooling(confirmedClock);
                }
                continue;
            }
            if (event.type == SDL_EVENT_KEY_DOWN && event.key.key == SDLK_0 && !event.key.repeat) {
                applyTimeControl({runningClock || advancing ? TimeAction::Pause : TimeAction::Live});
                continue;
            }
            if (event.type == SDL_EVENT_KEY_DOWN && !event.key.repeat && !navigation.opened &&
                (event.key.key == SDLK_B || event.key.key == SDLK_N)) {
                startSurfaceShearTrial(shearTrial, event.key.key == SDLK_B ? SurfaceShearRun::Flow : SurfaceShearRun::LoadToFailure);
                continue;
            }
            if (handleSurfaceNavigation(event, window, *viewport, inspector, navigation, controls, explorer, radiusMeters)) {
                if (navigation.opened) keepGlobeCameraOutsideMoon(navigation.camera, astronomy.moon, radiusMeters);
                if (navigation.opened || !controls.lookCaptured) teleport.cancel();
                continue;
            }
            const auto timeControl = handlePlanetSurfaceInput(event, window, inspector, explorer, controls);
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
                applyPlanetEventMapAction(*action, planetEvents, window, navigation, controls, explorer, heatingPatch.relief,
                    radiusMeters, input::computeDrawableAspectRatio(viewport->pixelWidth, viewport->pixelHeight))) {
                if (navigation.opened) keepGlobeCameraOutsideMoon(navigation.camera, astronomy.moon, radiusMeters);
                teleport.cancel();
            }
            if (!controls.lookCaptured) teleport.cancel();
            if (std::exchange(controls.teleportRequested, false)) teleport.request();
            if (const auto mode = inspector.consumePendingOrbitalDiagnosticOverlayMode()) navigation.mapMode = *mode;
            if (const auto step = inspector.takeImpactSeedStep()) {
                switchImpactSeed(*step);
                continue;
            }
            if (const auto run = inspector.takeSurfaceShearRunRequest()) startSurfaceShearTrial(shearTrial, *run);
            if (const auto selection = inspector.takeSurfaceHeatingSelection(); selection && *selection != requestedCenterConvection) {
                requestedCenterConvection = *selection;
                requestCooling(computing ? requestedClock : confirmedClock);
            }
            if (timeControl) applyTimeControl(*timeControl);
        }
        if (!controls.running) break;

        if (const auto result = coolingWorker.takeReady()) {
            computing = false;
            if (result->cooling) {
                const bool enteringLivePlay = !isPlanetGenerationComplete(confirmedClock) && isPlanetGenerationComplete(result->clock);
                publishCooling(*result->cooling, toTotalSeconds(result->clock) != toTotalSeconds(confirmedClock));
                confirmedClock = result->clock;
                if (enteringLivePlay) {
                    targetClock = confirmedClock;
                    runningClock = false;
                }
                if (advancing && areSimulationClocksEqual(confirmedClock, targetClock)) advancing = false;
                synchronizeAstronomy();
            } else {
                failed = true;
                if (!coolingReadings.planet->meltCooling) meltCoolingPlan.reset();
                runningClock = advancing = false;
                targetClock = confirmedClock;
                requestedCenterConvection = coolingReadings.centerConvection;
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

        if (advanceSurfaceShearTrial(shearTrial, realSeconds)) {
            placeSurfaceShearTrial(shearTrial, heatingPatch.relief);
            collision.invalidateTerrain();
            inspector.publishSurfaceShear(shearTrial);
        }
        teleport.applyCompleted(explorer, radiusMeters);
        if (!navigation.opened) {
            advanceSurfaceExplorer(collision, explorer, readPlanetSurfaceMotion(controls), radiusMeters,
                                   simulation::postImpact::surfaceGravityMetersPerSecondSquared,
                                   maximumAltitudeMeters, std::min(realSeconds, 0.1), &heatingPatch.relief);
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
        inspector.publishSurfaceSolarClock(confirmedClock, playerCoordinates.longitudeDegrees, astronomy.planet);
        inspector.publishSurfaceMoon(sky.moon);
        inspector.publishSurfaceEclipse(sky, !navigation.opened);
        const auto region = currentRegion();
        const double localTemperature = coolingReadings.planet->surfaceTemperaturesKelvin[region];
        inspector.publishPlanetMap(navigation.opened, navigation.mapMode, surfaceMap, region);
        inspector.publishPlanetEvents(navigation.opened, navigation.camera, planetEvents);
        inspector.publishPlanetSurfaceOverlay(navigation.opened, controls.lookCaptured, runningClock,
            computing || advancing, failed, isPlanetGenerationComplete(confirmedClock),
            advancing && isPlanetGenerationComplete(confirmedClock) ? computeSimulationClockDifferenceSeconds(targetClock, confirmedClock) : 0.0);
        if (inspector.planetSurfaceInspectorVisible()) {
            inspector.publishPlanetSurfaceReadings({
                .playerDirection = playerDirection,
                .regionIndex = region,
                .regionalTemperatureKelvin = localTemperature,
                .regionalSolidDepthMeters = coolingReadings.planet->surfaceContraction[region].solidDepthMeters,
                .groundElevationMeters = readSurfaceExplorerGroundElevationMeters(explorer, radiusMeters, &heatingPatch.relief),
                .altitudeMeters = explorer.altitudeMeters,
                .verticalMetersPerSecond = explorer.radialVelocityMetersPerSecond,
                .cruiseMetersPerSecond = controls.cruiseMetersPerSecond,
                .flying = explorer.flying,
                .visibleSurfaceChunks = navigation.opened ? std::nullopt : std::optional{renderer.visibleChunkCount()},
            });
        }
        if (!renderSurfaceFrame(window, graphicsDevice, renderer, inspector, explorer, stream, navigation,
                static_cast<float>(localTemperature), heatingPatch, surfaceMap, controls, teleport, skyLayout)) {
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
