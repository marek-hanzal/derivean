#include "desktop/fn/RunDesktop.hpp"

#include "desktop/fn/DrawDesktop.hpp"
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

    std::optional<render::device::GraphicsDevice> graphics;
    std::optional<ui::DiagnosticHud> desktop;
    PresentedFrame frame;
    const auto initializeGraphics = [&] {
        if (!graphics.emplace().initialize(window) ||
            !desktop.emplace().initialize(*graphics, viewport->pixelWidth, viewport->pixelHeight,
                                          input::computeWindowPixelDensity(*viewport), inspect,
                                          connection != nullptr)) {
            desktop.reset();
            graphics.reset();
            return false;
        }
        return true;
    };
    if (window && !initializeGraphics()) {
        std::fprintf(stderr, "[desktop] Interface initialization failed: %s\n", SDL_GetError());
        return 1;
    }
    std::fprintf(stderr, "[desktop] No planet available. This build has no planetary simulation.\n");
    bool redraw = window != nullptr;
    bool retryPending = false;
    const McpTools tools{
        .readState =
            [&] {
                return nlohmann::json{{"worldAvailable", false},
                                      {"headless", !window},
                                      {"inspectorVisible", desktop ? desktop->inspectorVisible() : inspect}};
            },
        .screenshot = [&]() -> nlohmann::json {
            if (redraw) {
                return nullptr;
            }
            if (!window) {
                if (!graphics &&
                    ((!SDL_WasInit(SDL_INIT_VIDEO) && !SDL_InitSubSystem(SDL_INIT_VIDEO)) || !initializeGraphics())) {
                    return nullptr;
                }
                if (drawDesktop(*graphics, *desktop, &frame) != DesktopFrameResult::Complete) {
                    return nullptr;
                }
            }
            return connection->capture(frame);
        }};

    // The status screen has no animation or clock. Poll local control even when there is nothing to present.
    while (!stopRequested.load(std::memory_order_relaxed)) {
        if (desktop) {
            SDL_Event event{};
            while (events.poll(event)) {
                desktop->handleEvent(event);
                redraw = window != nullptr;
            }
            if (!desktop->running()) {
                break;
            }
        }
        if (redraw && !(SDL_GetWindowFlags(window) & (SDL_WINDOW_MINIMIZED | SDL_WINDOW_HIDDEN))) {
            const auto outcome = drawDesktop(*graphics, *desktop, connection ? &frame : nullptr);
            if (outcome == DesktopFrameResult::Failed) {
                std::fprintf(stderr, "[desktop] Frame failed: %s\n", SDL_GetError());
                return 1;
            }
            redraw = outcome == DesktopFrameResult::Retry;
            if (redraw && !retryPending) {
                std::fprintf(stderr, "[desktop] Frame incomplete. Retrying before publishing a capture.\n");
            }
            retryPending = redraw;
        }
        if (connection) {
            connection->poll(tools);
        }
        if (window) {
            // A null event leaves the first input in the queue for DesktopEventQueue.
            SDL_WaitEventTimeout(nullptr, connection || redraw ? 5 : 100);
        } else {
            SDL_Delay(5);
        }
    }
    return 0;
}

} // namespace derivean::application
