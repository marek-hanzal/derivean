#include "desktop/fn/RunDesktop.hpp"

#include "desktop/fn/DrawDesktop.hpp"
#include "desktop/fn/HandleDesktopEvents.hpp"
#include "desktop/schema/DesktopScene.hpp"
#include "input/service/DesktopEventQueue.hpp"
#include "input/viewport/fn/DesktopViewportMetrics.hpp"
#include "mcp/schema/McpTools.hpp"
#include "mcp/service/McpSession.hpp"
#include "surface-explorer/fn/SurfaceExplorerSmoothing.hpp"

#include <algorithm>
#include <atomic>
#include <chrono>
#include <csignal>
#include <cstdio>
#include <optional>

namespace derivean::application {
namespace {

std::atomic_bool stopRequested = false;
static_assert(std::atomic_bool::is_always_lock_free);
constexpr SDL_WindowFlags concealedWindow = SDL_WINDOW_MINIMIZED | SDL_WINDOW_HIDDEN;

void stopDesktop(int) {
    stopRequested.store(true, std::memory_order_relaxed);
}

} // namespace

int runDesktop(SDL_Window* window, bool inspect, McpSession* connection) {
    if (connection) {
        std::signal(SIGINT, stopDesktop);
        std::signal(SIGTERM, stopDesktop);
#ifdef _WIN32
        std::signal(SIGBREAK, stopDesktop);
#endif
        if (!connection->open()) {
            std::fprintf(stderr, "[mcp] Could not open a private local socket.\n");
            return 1;
        }
    }

    input::DesktopEventQueue events;
    const auto viewport =
        window ? input::readDesktopViewport(window) : std::optional{input::DesktopViewport{1440, 900, 1440, 900}};
    if (!viewport || (window && !events.initialize(window))) {
        std::fprintf(stderr, "[desktop] Input initialization failed: %s\n", SDL_GetError());
        return 1;
    }

    DesktopScene scene;
    scene.planet.showInspector(inspect);
    scene.planet.resizeViewport(viewport->pixelWidth, viewport->pixelHeight,
                                input::computeWindowPixelDensity(*viewport));
    std::optional<render::device::GraphicsDevice> graphics;
    std::optional<ui::DiagnosticHud> desktop;
    PresentedFrame frame;

    const auto initializeGraphics = [&] {
        if (!graphics.emplace().initialize(window) ||
            !desktop.emplace().initialize(*graphics, viewport->pixelWidth, viewport->pixelHeight,
                                          input::computeWindowPixelDensity(*viewport), scene.planet.inspectorVisible(),
                                          connection != nullptr)) {
            desktop.reset();
            graphics.reset();
            return false;
        }
        desktop->bindPlanet(scene.planet);
        return true;
    };
    if (window && !initializeGraphics()) {
        std::fprintf(stderr, "[desktop] Interface initialization failed: %s\n", SDL_GetError());
        return 1;
    }

    bool redraw = window != nullptr;
    bool retryPending = false;
    std::uint64_t sceneRunIdentity = 0U;
    auto lastMotionClock = std::chrono::steady_clock::now();

    const auto synchronizeRun = [&](std::uint64_t runIdentity) {
        if (sceneRunIdentity != runIdentity) {
            sceneRunIdentity = runIdentity;
            scene.prepared.reset();
            frame.invalidate();
            redraw = window != nullptr;
        }
    };

    const auto hasPendingSurfaceStreaming = [&]() noexcept {
        return scene.planet.surfaceActive() && !scene.planet.surfaceMapOverlayOpen() &&
               (!desktop || !desktop->setupVisible()) && scene.surfaceRenderer.hasPendingProgressiveChunks();
    };
    const auto hasPendingGlobeTileStreaming = [&]() noexcept {
        return (!scene.planet.surfaceActive() || scene.planet.surfaceMapOverlayOpen()) &&
               (!desktop || !desktop->setupVisible()) && scene.globeBuffers.hasPendingGlobeTiles();
    };

    const McpTools tools{
        .planet = scene.planet,
        .headless = !window,
        .screenshot = [&]() -> nlohmann::json {
            if (redraw || !connection) {
                return nullptr;
            }
            if (window && frame.identity() && frame.identity()->planet &&
                frame.identity()->planet.get() != scene.planet.presented()) {
                return nullptr;
            }
            if (!window) {
                if (!graphics &&
                    ((!SDL_WasInit(SDL_INIT_VIDEO) && !SDL_InitSubSystem(SDL_INIT_VIDEO)) || !initializeGraphics())) {
                    return nullptr;
                }
                constexpr int maximumProgressiveConvergenceFrames = 64;
                for (int convergenceFrame = 0; convergenceFrame < maximumProgressiveConvergenceFrames;
                     ++convergenceFrame) {
                    if (drawDesktop(*graphics, *desktop, &frame, &scene) != DesktopFrameResult::Complete) {
                        return nullptr;
                    }
                    const bool globeTilesPending = hasPendingGlobeTileStreaming();
                    if (!hasPendingSurfaceStreaming() && !globeTilesPending) {
                        break;
                    }
                    if (globeTilesPending) {
                        scene.globeBuffers.waitForPendingGlobeTiles();
                    }
                }
            }
            return connection->capture(frame);
        },
    };

    while (!stopRequested.load(std::memory_order_relaxed) && (!desktop || desktop->running())) {
        if (window) {
            if (handleDesktopEvents(events, *desktop)) {
                redraw = true;
            }
            if (desktop->pollNotices()) {
                redraw = true;
            }
        }

        synchronizeRun(scene.planet.pollBackgroundState());

        const auto nowClock = std::chrono::steady_clock::now();
        const double elapsedSeconds =
            std::clamp(std::chrono::duration<double>(nowClock - lastMotionClock).count(), 0.0, 0.05);
        lastMotionClock = nowClock;
        bool activeSurfaceMotion = false;
        if (window && desktop && scene.planet.surfaceActive() && !scene.planet.surfaceMapOverlayOpen() &&
            !desktop->setupVisible() && !desktop->helpVisible() && !desktop->homeMenuVisible()) {
            const auto motion = desktop->consumeSurfaceMotion();
            const auto& explorer = scene.planet.surfaceState().explorer;
            const bool driving = motion.forward != 0.0 || motion.lateral != 0.0 ||
                                 (explorer.flying && motion.vertical != 0.0) || motion.jump;
            const bool airborne =
                !explorer.flying && (explorer.altitudeMeters > 0.0 || explorer.radialVelocityMetersPerSecond != 0.0);
            const bool transitioning = engine::surfaceExplorer::hasActiveSurfaceExplorerTransition(explorer);
            if ((driving || airborne || transitioning) && elapsedSeconds > 0.0) {
                if (const auto moved = scene.planet.stepSurfaceMotion(motion, elapsedSeconds); moved) {
                    activeSurfaceMotion = true;
                    redraw = true;
                }
            }
            if (scene.planet.surfaceState().liveTimePlaying && elapsedSeconds > 0.0) {
                if (const auto steppedLive = scene.planet.stepSurfaceLiveTime(elapsedSeconds); steppedLive) {
                    activeSurfaceMotion = true;
                    redraw = true;
                }
            }
        }

        const bool completedMapReady = scene.planet.hasCompletedMapPreparation();
        const auto current = scene.planet.read();
        if (window &&
            (completedMapReady || !scene.prepared || scene.prepared->status.snapshot != current.snapshot ||
             scene.prepared->status.phase != current.phase || scene.prepared->status.targetStep != current.targetStep ||
             scene.prepared->status.error != current.error || scene.prepared->view != scene.planet.view() ||
             scene.prepared->surface.surfaceRevision != scene.planet.surfaceState().surfaceRevision ||
             scene.prepared->inspectorVisible != scene.planet.inspectorVisible() || hasPendingSurfaceStreaming() ||
             hasPendingGlobeTileStreaming())) {
            redraw = true;
        }

        if (window && redraw && !(SDL_GetWindowFlags(window) & concealedWindow)) {
            const auto outcome = drawDesktop(*graphics, *desktop, &frame, &scene);
            if (outcome == DesktopFrameResult::Failed) {
                std::fprintf(stderr, "[desktop] Frame failed: %s\n", SDL_GetError());
                scene.releaseRenderResources();
                return 1;
            }
            const bool incomplete = outcome == DesktopFrameResult::Retry;
            redraw = incomplete || hasPendingSurfaceStreaming() || (SDL_GetWindowFlags(window) & concealedWindow);
            if (incomplete && !retryPending) {
                std::fprintf(stderr, "[desktop] Frame incomplete. Retrying before publishing a capture.\n");
            }
            retryPending = incomplete;
        }

        if (connection) {
            connection->poll(tools);
            synchronizeRun(scene.planet.read().runIdentity);
        }

        if (window) {
            const bool windowConcealed = (SDL_GetWindowFlags(window) & concealedWindow) != 0U;
            if ((activeSurfaceMotion || redraw) && !windowConcealed) {
                SDL_PumpEvents();
            } else {
                const bool backgroundWorkInFlight =
                    scene.planet.hasMapPreparationInFlight() || (!windowConcealed && hasPendingGlobeTileStreaming());
                int waitMilliseconds = connection ? 2 : (backgroundWorkInFlight ? 4 : 16);
                if (desktop) {
                    waitMilliseconds = desktop->noticeWaitTimeoutMilliseconds(waitMilliseconds);
                }
                SDL_WaitEventTimeout(nullptr, waitMilliseconds);
            }
        } else {
            SDL_Delay(5);
        }
    }

    // Release scene GPU buffers before graphics device shuts down.
    scene.releaseRenderResources();
    return 0;
}

} // namespace derivean::application
