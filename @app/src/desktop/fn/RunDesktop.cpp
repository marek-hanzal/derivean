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
    const McpTools tools{
        .readState =
            [&] {
                return nlohmann::json{{"worldAvailable", false},
                                      {"headless", !window},
                                      {"inspectorVisible", desktop ? desktop->inspectorVisible() : inspect}};
            },
        .screenshot = [&]() -> nlohmann::json {
            if (!window) {
                if (!graphics &&
                    ((!SDL_WasInit(SDL_INIT_VIDEO) && !SDL_InitSubSystem(SDL_INIT_VIDEO)) || !initializeGraphics())) {
                    return nullptr;
                }
                if (!drawDesktop(*graphics, *desktop, &frame)) {
                    return nullptr;
                }
            }
            return connection->capture(frame);
        }};

    while (!stopRequested.load(std::memory_order_relaxed)) {
        if (desktop) {
            SDL_Event event{};
            while (events.poll(event)) {
                desktop->handleEvent(event);
            }
            if (!desktop->running()) {
                break;
            }
        }
        if (window && !drawDesktop(*graphics, *desktop, connection ? &frame : nullptr)) {
            std::fprintf(stderr, "[desktop] Frame failed: %s\n", SDL_GetError());
            return 1;
        }
        if (connection) {
            connection->poll(tools);
        }
        if (!window) {
            SDL_Delay(5);
        }
    }
    return 0;
}

} // namespace derivean::application
