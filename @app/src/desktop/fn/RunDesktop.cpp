#include "desktop/fn/RunDesktop.hpp"

#include "desktop/fn/DrawDesktop.hpp"
#include "desktop/fn/HandleDesktopEvents.hpp"
#include "desktop/schema/DesktopScene.hpp"
#include "input/service/DesktopEventQueue.hpp"
#include "input/viewport/fn/DesktopViewportMetrics.hpp"
#include "mcp/schema/McpTools.hpp"
#include "mcp/service/McpSession.hpp"

#include <atomic>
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
    scene.planet.prepareStorage();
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
    bool raiseSaveErrorWindow = false;
    std::uint64_t sceneRunIdentity = 0;
    const auto synchronizeRun = [&](std::uint64_t runIdentity) {
        if (sceneRunIdentity != runIdentity) {
            sceneRunIdentity = runIdentity;
            if (desktop) {
                desktop->resetFlightInput();
            }
            scene.prepared.reset();
            scene.surface.reset();
            scene.cache = {};
            frame.invalidate();
            if (graphics) {
                graphics->voxelTerrainResources().clear();
            }
            redraw = window != nullptr;
        }
    };
    const auto invalidateLocalPresentation = [&] {
        const auto local = scene.planet.localTerrain();
        if (scene.prepared && scene.prepared->localTerrain &&
            (!local || scene.prepared->localTerrain->selectionIdentity != local->selectionIdentity)) {
            scene.prepared.reset();
            frame.invalidate();
            if (graphics) {
                graphics->voxelTerrainResources().clear();
            }
            redraw = window != nullptr;
        }
    };
    const McpTools tools{
        .planet = scene.planet, .headless = !window, .screenshot = [&]() -> nlohmann::json {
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
                if (drawDesktop(*graphics, *desktop, &frame, &scene) != DesktopFrameResult::Complete) {
                    return nullptr;
                }
            }
            return connection->capture(frame);
        }};

    // A worker can publish while the window has no input. Headless rendering stays on demand.
    while (!stopRequested.load(std::memory_order_relaxed)) {
        if (window) {
            redraw = handleDesktopEvents(events, *desktop) || redraw;
            desktop->pollQuitAfterSave();
            if (!desktop->running()) {
                break;
            }
        }
        // Consume queued input against the current display before installing a completed load.
        synchronizeRun(scene.planet.pumpStorage());
        if (window) {
            redraw = desktop->advanceFlight(SDL_GetTicksNS()) || redraw;
            redraw = desktop->expireFlightFeedback() || redraw;
        }
        scene.planet.pumpLocalTerrain();
        invalidateLocalPresentation();
        if (window) {
            redraw = redraw || scene.planet.needsRedraw();
            const auto flags = SDL_GetWindowFlags(window);
            if (!raiseSaveErrorWindow && (flags & concealedWindow) && desktop->quitFailureNeedsPresentation()) {
                // SDL's restore request can complete in a later event cycle (docs/credits.md).
                raiseSaveErrorWindow = true;
                if (((flags & SDL_WINDOW_HIDDEN) && !SDL_ShowWindow(window)) ||
                    ((SDL_GetWindowFlags(window) & SDL_WINDOW_MINIMIZED) && !SDL_RestoreWindow(window))) {
                    std::fprintf(stderr, "[desktop] Could not restore the save error window: %s\n", SDL_GetError());
                }
            }
            if (raiseSaveErrorWindow && !(SDL_GetWindowFlags(window) & concealedWindow)) {
                raiseSaveErrorWindow = false;
                if (!SDL_RaiseWindow(window)) {
                    std::fprintf(stderr, "[desktop] Could not raise the save error window: %s\n", SDL_GetError());
                }
                redraw = true;
            }
        }
        if (window && redraw && !(SDL_GetWindowFlags(window) & concealedWindow)) {
            const auto outcome = drawDesktop(*graphics, *desktop, &frame, &scene);
            if (outcome == DesktopFrameResult::Failed) {
                std::fprintf(stderr, "[desktop] Frame failed: %s\n", SDL_GetError());
                return 1;
            }
            const bool incomplete = outcome == DesktopFrameResult::Retry;
            // A retry or a window concealed during drawing can leave the error unseen.
            redraw = incomplete || (SDL_GetWindowFlags(window) & concealedWindow) ||
                     desktop->windowFramePresented(*scene.prepared);
            if (incomplete && !retryPending) {
                std::fprintf(stderr, "[desktop] Frame incomplete. Retrying before publishing a capture.\n");
            }
            retryPending = incomplete;
        }
        if (connection) {
            connection->poll(tools);
            synchronizeRun(scene.planet.read().runIdentity);
            invalidateLocalPresentation();
        }
        if (window) {
            // Play and map arrivals can enter flight during publication, after this iteration's input.
            desktop->synchronizeFlightInput();
            // A null event leaves the first input in the queue for DesktopEventQueue.
            SDL_WaitEventTimeout(nullptr, connection || redraw ? 5 : 16);
        } else {
            SDL_Delay(5);
        }
    }
    return 0;
}

} // namespace derivean::application
