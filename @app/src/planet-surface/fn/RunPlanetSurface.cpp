#include "planet-surface/fn/RunPlanetSurface.hpp"

#include "device/service/GraphicsDevice.hpp"
#include "frame-capture/service/PresentedFrame.hpp"
#include "input/service/DesktopEventQueue.hpp"
#include "input/viewport/fn/DesktopViewportMetrics.hpp"
#include "mcp/service/McpSession.hpp"
#include "planet-checkpoint/fn/CheckpointControl.hpp"
#include "planet-checkpoint/fn/PlanetCheckpoint.hpp"
#include "planet-surface-astronomy/fn/KeepGlobeCameraOutsideMoon.hpp"
#include "planet-surface-frame/fn/RenderPlanetSurfaceFrame.hpp"
#include "planet-surface-input/fn/HandlePlanetSurfaceInput.hpp"
#include "planet-surface-input/fn/PlayerClock.hpp"
#include "planet-surface-input/fn/QueuePlanetSurfaceMotion.hpp"
#include "planet-surface-map/fn/BuildPlanetSurfaceMap.hpp"
#include "planet-surface-map/fn/SelectPlanetSurfaceMapLayer.hpp"
#include "planet-surface-navigation/fn/CenterSurfaceNavigation.hpp"
#include "planet-surface-site/fn/BuildSurfaceSpawn.hpp"
#include "planet-surface/fn/AdvancePlanetSurfaceTimeline.hpp"
#include "planet-surface/fn/BuildPlanetSurfaceMcpTools.hpp"
#include "planet-surface/fn/ProcessPlanetSurfaceEvents.hpp"
#include "planet-surface/fn/PublishPlanetSurfaceFrame.hpp"
#include "planet-surface/schema/PlanetSurfaceSessionState.hpp"
#include "planet/fn/PlanetState.hpp"
#include "surface-chunk-stream/constant/SurfaceChunkResolution.hpp"
#include "surface-chunk-stream/fn/UpdateSurfaceChunkStream.hpp"
#include "surface-destination/fn/SurfaceDestination.hpp"
#include "surface-explorer/constant/SurfaceExplorerSettings.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"

#include "planet-view/fn/PlanetView.hpp"
#include <atomic>
#include <cmath>
#include <csignal>
#include <cstdio>
#include <exception>
#include <optional>
#include <utility>

namespace derivean::application {

namespace {

using namespace engine::surfaceExplorer;

std::atomic_bool stopRequested = false;
static_assert(std::atomic_bool::is_always_lock_free);

void stopSurface(int) {
    stopRequested.store(true, std::memory_order_relaxed);
}

} // namespace

int runPlanetSurface(SDL_Window* window, PlanetLaunchMode launchMode, McpSession* mcp,
                     simulation::planet::PlanetConfiguration configuration,
                     const simulation::planet::CheckpointOptions& checkpoint) try {
    const auto viewport =
        window ? input::readDesktopViewport(window) : std::optional{input::DesktopViewport{1440, 900, 1440, 900}};
    input::DesktopEventQueue events;
    if (!viewport || (window && !events.initialize(window))) {
        std::fprintf(stderr, "[surface] Desktop initialization failed: %s\n", SDL_GetError());
        return 1;
    }
    if (mcp) {
        std::signal(SIGINT, stopSurface);
        std::signal(SIGTERM, stopSurface);
#ifdef _WIN32
        std::signal(SIGBREAK, stopSurface);
#endif
    }

    std::optional<render::device::GraphicsDevice> graphicsDevice;
    std::optional<render::world::PlanetSurfaceRenderer> renderer;
    PresentedFrame frame;
    ui::DiagnosticHud inspector;
    inspector.setVisible(window != nullptr);
    SurfaceTeleport teleport;
    const auto initializeGraphics = [&] {
        if (!graphicsDevice.emplace().initialize(window) || !renderer.emplace().initialize(*graphicsDevice)) {
            renderer.reset();
            graphicsDevice.reset();
            return false;
        }
        return true;
    };
    if (window && (!initializeGraphics() || !teleport.initialize(*graphicsDevice) ||
                   !inspector.initialize(*graphicsDevice, viewport->pixelWidth, viewport->pixelHeight,
                                         input::computeWindowPixelDensity(*viewport), "ui/planet-surface.rml") ||
                   !inspector.initializePlanetSeedControls() || !inspector.initializePlanetEventControls() ||
                   !inspector.initializePlanetSurfaceInspector() || !inspector.initializePlanetLandingControls() ||
                   !inspector.initializePlanetGridControls())) {
        std::fprintf(stderr, "[surface] Renderer initialization failed: %s\n", SDL_GetError());
        return 1;
    }

    PlanetSurfaceSessionState session{};
    session.checkpoint.options = checkpoint;
    if (!checkpoint.load.empty()) {
        auto loaded = simulation::planet::loadCheckpoint(checkpoint.load, checkpoint.residentBlocks);
        session.timeline = {loaded.planet.clock, loaded.planet.clock, loaded.completedTicks, loaded.completedTicks};
        session.snapshotRevision = loaded.revision;
        session.planetState = std::move(loaded.planet);
    } else if (auto initialPlanet = simulation::planet::initializePlanet(configuration)) {
        session.planetState = std::move(*initialPlanet);
    } else {
        std::fprintf(stderr, "[surface] Could not initialize the planet.\n");
        return 1;
    }

    PlayerMotionWorker playerWorker;
    PlanetStepWorker planetWorker;
    session.window = window;
    session.launchMode = launchMode;
    session.viewport = *viewport;
    session.renderer = renderer ? &*renderer : nullptr;
    session.inspector = &inspector;
    session.teleport = &teleport;
    session.playerWorker = &playerWorker;
    session.planetWorker = &planetWorker;
    session.explorer = buildSurfaceSpawn(session.planetState.grid.get());
    session.terrain = std::make_shared<const SurfaceRelief>(
        SurfaceRelief{.planetaryCells = buildPlanetarySurfaceRelief(session.planetState.grid)});
    session.hasLanded = !window && launchMode == PlanetLaunchMode::Player;
    session.surfaceMap = render::world::buildPlanetSurfaceMap(
        session.planetState.grid, session.nextSurfaceMapRevision++, session.worldRunIdentifier,
        session.snapshotRevision, session.planetState.incidentSolarIrradianceWattsPerSquareMeter,
        session.planetState.materials.get());
    if (!render::world::coversPlanetGrid(session.surfaceMap.cellVolume, *session.planetState.grid)) {
        std::fprintf(stderr, "[surface] Could not sample the world volume grid.\n");
        return 1;
    }
    if (const auto& energy = session.planetState.incidentSolarEnergy) {
        session.surfaceMap.solarEnergy =
            render::world::buildSolarEnergyLayer(energy->joulesPerSquareMeter, energy->durationSeconds);
    }
    inspector.publishPlanetSize(session.planetState.grid->planetRadiusMeters);
    if (launchMode == PlanetLaunchMode::GenerationInspector) {
        const float aspectRatio =
            input::computeDrawableAspectRatio(session.viewport.pixelWidth, session.viewport.pixelHeight);
        session.navigation.opened = true;
        session.navigation.mapMode = engine::camera::OrbitalDiagnosticOverlayMode::CellVolume;
        session.navigation.showRegionGrid = false;
        centerSurfaceNavigationOn(
            session.navigation.camera,
            surfaceExplorerDirection(session.explorer, session.planetState.grid->planetRadiusMeters), aspectRatio);
        keepGlobeCameraOutsideMoon(session.navigation.camera, session.planetState.astronomy.moon,
                                   session.planetState.grid->planetRadiusMeters);
        if (inspector.visible() && !inspector.planetSurfaceInspectorVisible()) {
            inspector.togglePlanetSurfaceInspector();
        }
    } else {
        if (window) {
            startPlayerGenerationSession(session, checkpoint.load.empty());
        }
    }

    const auto draw = [&](double realSeconds) {
        session.navigation.sessionStage = resolveCurrentPlanetSessionStage(session);
        if (!session.navigation.opened) {
            updateSurfaceChunkStream(session.stream, session.explorer.chartMeters);
        }
        const auto skyLayout = preparePlanetSurfaceFrame(session, realSeconds);
        const FrameIdentity identity{session.worldRunIdentifier, session.snapshotRevision,
                                     session.timeline.confirmedClock, readPlanetView(session)};
        return renderSurfaceFrame(window, mcp ? &frame : nullptr, identity, session.viewport.pixelWidth,
                                  session.viewport.pixelHeight, *graphicsDevice, *renderer, inspector,
                                  surfaceCameraPose(session), session.stream, session.navigation, *session.terrain,
                                  session.surfaceMap, session.controls, teleport, skyLayout);
    };
    auto mcpTools = buildPlanetSurfaceMcpTools(session);
    mcpTools.screenshot = [&]() -> nlohmann::json {
        if (!window) {
            if (!renderer) {
                if ((!SDL_WasInit(SDL_INIT_VIDEO) && !SDL_InitSubSystem(SDL_INIT_VIDEO)) || !initializeGraphics()) {
                    return nullptr;
                }
                session.renderer = &*renderer;
            }
            if (!draw(0.0)) {
                return nullptr;
            }
        }
        return mcp->capture(frame);
    };
    auto previousFrame = SDL_GetTicksNS();
    while (session.controls.running && !stopRequested.load(std::memory_order_relaxed)) {
        const auto now = SDL_GetTicksNS();
        const double realSeconds = static_cast<double>(now - previousFrame) / static_cast<double>(SDL_NS_PER_SECOND);
        previousFrame = now;

        pollCheckpoint(session);
        pollPlayerMotion(session);
        pollPlanetStep(session);
        if (window) {
            processPlanetSurfaceEvents(session, events);
        } else if (SDL_WasInit(SDL_INIT_VIDEO)) {
            // After the first offscreen request, service native video events without player input.
            SDL_Event event{};
            while (SDL_PollEvent(&event)) {
                if (event.type == SDL_EVENT_QUIT) {
                    session.controls.running = false;
                }
            }
        }
        if (!session.controls.running) {
            break;
        }

        if (mcp) {
            mcp->poll(mcpTools);
        }
        advanceLivePlanetClock(session, now);
        if (window) {
            auto destination = surfaceCameraPose(session);
            if (teleport.applyCompleted(destination, session.planetState.grid->planetRadiusMeters,
                                        session.worldRunIdentifier, session.terrain->revision)) {
                session.explorer = destination;
                placePlayerAtCurrentTime(session);
            }
        }
        advancePlayerClock(session);
        if (!window) {
            SDL_Delay(session.computing || session.runningClock ? 1U : 5U);
            continue;
        }
        if (!draw(realSeconds)) {
            std::fprintf(stderr, "[surface] Could not draw the frame: %s\n", SDL_GetError());
            return 1;
        }
    }
    pollCheckpoint(session, true);
    return 0;
} catch (const std::exception& error) {
    std::fprintf(stderr, "[surface] Surface gameplay failed: %s\n", error.what());
    return 1;
}

} // namespace derivean::application
