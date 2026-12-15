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
    std::uint64_t sceneRunIdentity = 0U;

    const auto synchronizeRun = [&](std::uint64_t runIdentity) {
        if (sceneRunIdentity != runIdentity) {
            sceneRunIdentity = runIdentity;
            scene.prepared.reset();
            frame.invalidate();
            redraw = window != nullptr;
        }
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
                if (drawDesktop(*graphics, *desktop, &frame, &scene) != DesktopFrameResult::Complete) {
                    return nullptr;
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
            desktop->pollQuitAfterSave();
            if (desktop->quitFailureNeedsPresentation()) {
                redraw = true;
            }
        }

        synchronizeRun(scene.planet.pumpStorage());
        const auto current = scene.planet.readWithStorage();
        if (window &&
            (!scene.prepared || scene.prepared->status.snapshot != current.run.snapshot ||
             scene.prepared->status.phase != current.run.phase ||
             scene.prepared->status.targetStep != current.run.targetStep ||
             scene.prepared->status.error != current.run.error ||
             scene.prepared->storageOperation != current.operation || scene.prepared->view != scene.planet.view() ||
             scene.prepared->inspectorVisible != scene.planet.inspectorVisible())) {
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
        }

        if (window) {
            SDL_WaitEventTimeout(nullptr, connection || redraw ? 5 : 16);
        } else {
            SDL_Delay(5);
        }
    }

    // Release scene GPU buffers before graphics device shuts down.
    scene.releaseRenderResources();
    return 0;
}

} // namespace derivean::application
