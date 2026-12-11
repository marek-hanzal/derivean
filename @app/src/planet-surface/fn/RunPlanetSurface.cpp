#include "planet-surface/fn/RunPlanetSurface.hpp"

#include "astronomy/fn/PlanetaryAstronomy.hpp"
#include "device/service/GraphicsDevice.hpp"
#include "frame-capture/service/PresentedFrame.hpp"
#include "input/service/DesktopEventQueue.hpp"
#include "input/viewport/fn/DesktopViewportMetrics.hpp"
#include "mcp/service/McpSession.hpp"
#include "planet-surface-astronomy/fn/KeepGlobeCameraOutsideMoon.hpp"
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
#include "secular-thermal/constant/SecularThermalConstants.hpp"
#include "sphere/constant/PlanetaryGridResolution.hpp"
#include "sphere/fn/BuildVoronoiSphereGrid.hpp"
#include "surface-chunk-stream/constant/SurfaceChunkResolution.hpp"
#include "surface-chunk-stream/fn/UpdateSurfaceChunkStream.hpp"
#include "surface-destination/fn/SurfaceDestination.hpp"
#include "surface-explorer/constant/SurfaceExplorerSettings.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"
#include "tectonic-events/fn/ReadTectonicPlanetEvents.hpp"

#include "planet-view/fn/PlanetView.hpp"
#include <atomic>
#include <cmath>
#include <csignal>
#include <cstdio>
#include <exception>
#include <optional>
#include <thread>
#include <utility>

namespace derivean::application {

namespace {

using namespace engine::surfaceExplorer;
constexpr double planetSurfaceRadiusMeters = simulation::secularThermal::planetReferenceRadiusMeters;

std::atomic_bool stopRequested = false;
static_assert(std::atomic_bool::is_always_lock_free);

void stopSurface(int) {
    stopRequested.store(true, std::memory_order_relaxed);
}

} // namespace

int runPlanetSurface(SDL_Window* window, PlanetLaunchMode launchMode, McpSession* mcp) try {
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
                   !inspector.initializeImpactSeedControls() || !inspector.initializePlanetEventControls() ||
                   !inspector.initializePlanetSurfaceInspector() || !inspector.initializePlanetLandingControls() ||
                   !inspector.initializePlanetGridControls())) {
        std::fprintf(stderr, "[surface] Renderer initialization failed: %s\n", SDL_GetError());
        return 1;
    }

    const std::uint64_t initialImpactSeed = simulation::secularThermal::defaultPlanetImpactSeed;
    auto initialPlanet = makeInitialPlanetSecularThermalState(initialImpactSeed);
    if (!initialPlanet.lastAdvanceSucceeded) {
        std::fprintf(stderr, "[surface] Could not initialize the post-impact planet.\n");
        return 1;
    }

    SurfacePlayerCollision collision;
    SurfaceCoolingWorker coolingWorker;
    PlanetSurfaceSessionState session{};
    session.window = window;
    session.launchMode = launchMode;
    session.viewport = *viewport;
    session.renderer = renderer ? &*renderer : nullptr;
    session.inspector = &inspector;
    session.teleport = &teleport;
    session.collision = &collision;
    session.coolingWorker = &coolingWorker;
    session.activeImpactSeed = initialImpactSeed;
    session.initialSecularThermalState = initialPlanet;
    session.secularThermalState = std::move(initialPlanet);
    session.explorer = buildSurfaceSpawn(session.secularThermalState.grid.get());
    session.terrain.planetaryCells = buildSecularPlanetarySurfaceRelief(session.secularThermalState);
    session.planetEvents =
        engine::planetEvent::readTectonicPlanetEvents(session.secularThermalState, &*session.terrain.planetaryCells);
    session.hasLanded = !window && launchMode == PlanetLaunchMode::Player;
    session.orbitConfiguration = simulation::astronomy::makePostImpactOrbitConfiguration();
    session.orbitConfiguration.modernSolarCoronaDensityModel =
        simulation::astronomy::SolarCoronaDensityModel::PredictiveScienceEclipse2020;
    session.astronomy =
        simulation::astronomy::evaluatePlanetSkyAstronomy(session.orbitConfiguration, session.astronomyClock);

    if (inspector.visible()) {
        inspector.publishPlanetSize(planetSurfaceRadiusMeters);
        publishPlanetOriginSummary(inspector, session.initialSecularThermalState);
    }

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
        session.surfaceMap = buildActivePlanetSurfaceMap(session);
        highDetailGridPrewarmThread = std::jthread([] {
            static_cast<void>(simulation::sphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(
                simulation::sphere::highDetailPlanetarySubdivisionLevel, planetSurfaceRadiusMeters));
        });
        centerSurfaceNavigationOn(session.navigation.camera,
                                  surfaceExplorerDirection(session.explorer, planetSurfaceRadiusMeters), aspectRatio);
        keepGlobeCameraOutsideMoon(session.navigation.camera, session.astronomy.moon, planetSurfaceRadiusMeters);
        if (inspector.visible() && !inspector.planetSurfaceInspectorVisible()) {
            inspector.togglePlanetSurfaceInspector();
        }
    } else {
        session.surfaceMap = buildActivePlanetSurfaceMap(session);
        if (window) {
            startPlayerGenerationSession(session);
        }
    }

    const auto draw = [&](double realSeconds) {
        session.navigation.sessionStage = resolveCurrentPlanetSessionStage(session);
        if (!session.navigation.opened) {
            updateSurfaceChunkStream(session.stream, session.explorer.chartMeters);
        }
        float localSurfaceTemperatureKelvin = 0.0f;
        const auto skyLayout = preparePlanetSurfaceFrame(session, realSeconds, localSurfaceTemperatureKelvin);
        const FrameIdentity identity{session.worldRunIdentifier, session.snapshotRevision,
                                     session.timeline.confirmedClock,
                                     readPlanetView(session.navigation, inspector.visible())};
        return renderSurfaceFrame(window, mcp ? &frame : nullptr, identity, session.viewport.pixelWidth,
                                  session.viewport.pixelHeight, *graphicsDevice, *renderer, inspector, session.explorer,
                                  session.stream, session.navigation, localSurfaceTemperatureKelvin, session.terrain,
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

        pollPlanetCoolingWorker(session);
        if (mcp) {
            mcp->poll(mcpTools);
        }
        advanceLivePlanetClock(session, now);
        if (!window) {
            SDL_Delay(session.computing || session.runningClock ? 1U : 5U);
            continue;
        }
        if (!session.computing) {
            teleport.applyCompleted(session.explorer, planetSurfaceRadiusMeters, session.worldRunIdentifier,
                                    session.terrain.revision);
        }
        if (!draw(realSeconds)) {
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
