// Cohesive desktop window, input, MCP, background pipeline pre-warm, and frame presentation loop (253 lines).
#include "desktop/fn/RunDesktop.hpp"

#include "desktop/fn/DesktopFramePacing.hpp"
#include "desktop/fn/DrawDesktop.hpp"
#include "desktop/fn/HandleDesktopEvents.hpp"
#include "desktop/fn/StepDesktopSurfaceMotion.hpp"
#include "desktop/schema/DesktopScene.hpp"
#include "frame-arena/service/ThreadLocalFrameArena.hpp"
#include "input/service/DesktopEventQueue.hpp"
#include "input/viewport/fn/DesktopViewportMetrics.hpp"
#include "mcp/schema/McpTools.hpp"
#include "mcp/service/McpSession.hpp"

#include "planet/service/PlanetControl.hpp"
#include <algorithm>
#include <atomic>
#include <chrono>
#include <csignal>
#include <cstdio>
#include <nlohmann/json.hpp>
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
    stopRequested.store(false, std::memory_order_relaxed);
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

    std::optional<render::device::GraphicsDevice> graphics;
    DesktopScene scene;
    scene.planet.showInspector(inspect);
    scene.planet.resizeViewport(viewport->pixelWidth, viewport->pixelHeight,
                                input::computeWindowPixelDensity(*viewport));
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
        static_cast<void>(scene.pipelinePrewarmScheduler.start(*graphics));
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
    std::chrono::steady_clock::time_point lastRunningSnapshotRedrawClock{};
    bool hasLastRunningSnapshotRedraw = false;

    const auto synchronizeRun = [&](std::uint64_t runIdentity) {
        if (sceneRunIdentity != runIdentity) {
            sceneRunIdentity = runIdentity;
            scene.planet.retireOffMainThread(std::move(scene.prepared));
            if (auto previousIdentity = frame.invalidate(); previousIdentity) {
                scene.planet.retireOffMainThread(std::move(previousIdentity->planet));
            }
            hasLastRunningSnapshotRedraw = false;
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
            if (window) {
                PresentedFrame onDemandCapture;
                if (drawDesktop(*graphics, *desktop, &onDemandCapture, &scene) != DesktopFrameResult::Complete) {
                    return nullptr;
                }
                if (onDemandCapture.identity() && onDemandCapture.identity()->planet &&
                    onDemandCapture.identity()->planet.get() != scene.planet.presented()) {
                    return nullptr;
                }
                nlohmann::json capturedResult = connection->capture(onDemandCapture);
                if (auto retired = onDemandCapture.invalidate(); retired) {
                    scene.planet.retireOffMainThread(std::move(retired->planet));
                }
                return capturedResult;
            }
            if (!graphics &&
                ((!SDL_WasInit(SDL_INIT_VIDEO) && !SDL_InitSubSystem(SDL_INIT_VIDEO)) || !initializeGraphics())) {
                return nullptr;
            }
            constexpr int maximumProgressiveConvergenceFrames = 64;
            for (int convergenceFrame = 0; convergenceFrame < maximumProgressiveConvergenceFrames; ++convergenceFrame) {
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
            return connection->capture(frame);
        },
    };

    while (!stopRequested.load(std::memory_order_relaxed) && (!desktop || desktop->running())) {
        const engine::frameArena::ScopedFrameArenaReset frameArenaResetGuard;
        synchronizeRun(scene.planet.pollBackgroundState());

        if (window) {
            if (handleDesktopEvents(events, *desktop)) {
                redraw = true;
            }
            if (desktop->pollNotices()) {
                redraw = true;
            }
        }

        const auto nowClock = std::chrono::steady_clock::now();
        const double elapsedSeconds =
            std::clamp(std::chrono::duration<double>(nowClock - lastMotionClock).count(), 0.0, 0.05);
        lastMotionClock = nowClock;
        const bool activeSurfaceMotion = window && desktop && stepDesktopSurfaceMotion(scene, *desktop, elapsedSeconds);
        if (activeSurfaceMotion) {
            redraw = true;
        }

        const bool completedMapReady = scene.planet.hasCompletedMapPreparation();
        DesktopFramePacingDecision pacing{};
        {
            auto current = scene.planet.read();
            if (window) {
                pacing = evaluateDesktopFramePacing(
                    scene.prepared.get(), current, scene.planet.view(), scene.planet.fastGenerationMode(),
                    scene.planet.surfaceState().surfaceRevision, scene.planet.inspectorVisible(), completedMapReady,
                    hasPendingSurfaceStreaming(), hasPendingGlobeTileStreaming(), nowClock,
                    lastRunningSnapshotRedrawClock, hasLastRunningSnapshotRedraw,
                    scene.planet.performanceOverlayVisible(), scene.planet.clayGeometryMode(),
                    scene.planet.temporalResolutionMode(), scene.planet.temporalFixedRenderScale());
                if (pacing.shouldRedraw) {
                    redraw = true;
                }
            }
            if (current.snapshot && current.snapshot.use_count() == 1 &&
                (!scene.prepared || current.snapshot != scene.prepared->status.snapshot)) {
                scene.planet.retireOffMainThread(std::move(current.snapshot));
            }
        }

        if (window && redraw && !(SDL_GetWindowFlags(window) & concealedWindow)) {
            const auto outcome = drawDesktop(*graphics, *desktop, nullptr, &scene);
            if (outcome == DesktopFrameResult::Failed) {
                std::fprintf(stderr, "[desktop] Frame failed: %s\n", SDL_GetError());
                scene.releaseRenderResources();
                return 1;
            }
            if (scene.prepared && scene.prepared->status.phase == engine::planetRun::Phase::running) {
                lastRunningSnapshotRedrawClock = std::chrono::steady_clock::now();
                hasLastRunningSnapshotRedraw = true;
            } else {
                hasLastRunningSnapshotRedraw = false;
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
                    scene.planet.hasMapPreparationInFlight() || scene.planet.hasPendingSurfaceTimeTransition() ||
                    scene.planet.surfaceFlowCatchUpPending() || (!windowConcealed && hasPendingGlobeTileStreaming());
                int waitMilliseconds = connection ? 2 : (backgroundWorkInFlight ? 4 : 16);
                if (pacing.runningSnapshotDeferred) {
                    waitMilliseconds = std::min(waitMilliseconds, pacing.deferredWaitMilliseconds);
                }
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
