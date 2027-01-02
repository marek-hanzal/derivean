#include "desktop/fn/DesktopFrameProfilerHooks.hpp"
#include "desktop/fn/RunDesktop.hpp"
#include "mcp/service/McpSession.hpp"
#include "planet-generation/fn/RunPlanetGenerationCommand.hpp"

#include <SDL3/SDL.h>
#include <SDL3/SDL_main.h>
#include <cstddef>
#include <cstdio>
#include <memory>
#include <string_view>
#include <vector>

static int runApplication(int argumentCount, char** argumentValues) {
    using namespace derivean::application;
    bool localControl = false;
    bool headless = false;
    bool inspect = false;
    for (int argumentIndex = 1; argumentIndex < argumentCount; ++argumentIndex) {
        const std::string_view option = argumentValues[argumentIndex];
        if (option == "--mcp" && !localControl) {
            localControl = true;
        } else if (option == "--headless" && !headless) {
            headless = true;
        } else if (option == "--inspect" && !inspect) {
            inspect = true;
        } else if (option == "--load-checkpoint" || option == "--save-checkpoint") {
            std::fprintf(stderr, "[application] Incompatible checkpoint. No planet available. No file was opened.\n");
            return 1;
        } else {
            std::fprintf(stderr,
                         "Usage: derivean [--inspect] [--mcp [--headless]] | derivean --generate-planet [options]\n");
            return 1;
        }
    }
    if (headless && !localControl) {
        std::fprintf(stderr, "[application] --headless requires --mcp. Use --mcp --headless.\n");
        return 1;
    }

    McpSession connection;
    if (headless) {
#ifdef __APPLE__
        SDL_SetHint(SDL_HINT_MAC_BACKGROUND_APP, "1");
#endif
        return runDesktop(nullptr, inspect, &connection);
    }
    SDL_SetHint(SDL_HINT_MOUSE_FOCUS_CLICKTHROUGH, "1");
    static_cast<void>(installDesktopSdlAllocationTracking());
    if (!SDL_Init(SDL_INIT_VIDEO)) {
        std::fprintf(stderr, "[application] SDL_Init failed: %s\n", SDL_GetError());
        return 1;
    }
    const std::unique_ptr<SDL_Window, decltype(&SDL_DestroyWindow)> window(
        SDL_CreateWindow("DeRivean", 1440, 900, SDL_WINDOW_RESIZABLE | SDL_WINDOW_HIGH_PIXEL_DENSITY),
        SDL_DestroyWindow);
    if (!window || !SDL_SetWindowMinimumSize(window.get(), 480, 380)) {
        std::fprintf(stderr, "[application] Window creation failed: %s\n", SDL_GetError());
        return 1;
    }
    SDL_RaiseWindow(window.get());
    return runDesktop(window.get(), inspect, localControl ? &connection : nullptr);
}

int main(int argumentCount, char** argumentValues) {
    if (argumentCount >= 2 && std::string_view(argumentValues[1]) == "--generate-planet") {
        try {
            std::vector<std::string_view> planetArguments;
            planetArguments.reserve(static_cast<std::size_t>(argumentCount - 2));
            for (int argumentIndex = 2; argumentIndex < argumentCount; ++argumentIndex) {
                planetArguments.emplace_back(argumentValues[argumentIndex]);
            }
            return derivean::application::planetGeneration::runPlanetGenerationCommand(planetArguments);
        } catch (const std::exception& failure) {
            std::fprintf(stderr, "[generate-planet] Fatal error: %s\n", failure.what());
            return 1;
        }
    }
    if (argumentCount == 2 &&
        (std::string_view(argumentValues[1]) == "--help" || std::string_view(argumentValues[1]) == "-h")) {
        std::printf("Usage:\n"
                    "  derivean [--inspect] [--mcp [--headless]]\n"
                    "  derivean --generate-planet --out <file.drvplanet> [options]\n"
                    "  derivean --generate-planet --inspect <file.drvplanet> [--verify-step <step>]\n"
                    "  derivean --generate-planet --help\n");
        return 0;
    }

    int result = 1;
    try {
        result = runApplication(argumentCount, argumentValues);
    } catch (const std::exception& failure) {
        std::fprintf(stderr, "[application] %s\n", failure.what());
    }
    SDL_Quit();
    return result;
}
