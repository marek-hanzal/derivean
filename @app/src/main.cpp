#include "mcp/service/McpSession.hpp"
#include "planet-session/schema/PlanetLaunchMode.hpp"
#include "planet-surface/fn/RunPlanetSurface.hpp"

#include <SDL3/SDL.h>
#include <SDL3/SDL_main.h>
#include <cstdio>
#include <string_view>

int main(int argumentCount, char** argumentValues) {
    bool enableMcp = false;
    auto launchMode = derivean::application::PlanetLaunchMode::Player;
    for (int argumentIndex = 1; argumentIndex < argumentCount; ++argumentIndex) {
        const std::string_view option = argumentValues[argumentIndex];
        if (option == "--mcp" && !enableMcp) {
            enableMcp = true;
        } else if (option == "--generation-inspector" &&
                   launchMode == derivean::application::PlanetLaunchMode::Player) {
            launchMode = derivean::application::PlanetLaunchMode::GenerationInspector;
        } else {
            std::fprintf(stderr, "Usage: derivean [--generation-inspector] [--mcp]\n");
            return 1;
        }
    }
    derivean::application::McpSession mcp;
    if (enableMcp && !mcp.open()) {
        std::fprintf(stderr, "[mcp] Could not reserve stdin and stdout. Launch through an MCP stdio client.\n");
        return 1;
    }
    if (!SDL_Init(SDL_INIT_VIDEO)) {
        std::fprintf(stderr, "[application] SDL_Init failed: %s\n", SDL_GetError());
        return 1;
    }
    SDL_Window* mainWindow =
        SDL_CreateWindow("DeRivean", 1440, 900, SDL_WINDOW_RESIZABLE | SDL_WINDOW_HIGH_PIXEL_DENSITY);
    if (mainWindow == nullptr) {
        std::fprintf(stderr, "[application] SDL_CreateWindow failed: %s\n", SDL_GetError());
        SDL_Quit();
        return 1;
    }
    const int exitCode = derivean::application::runPlanetSurface(mainWindow, launchMode, enableMcp ? &mcp : nullptr);
    SDL_DestroyWindow(mainWindow);
    SDL_Quit();
    return exitCode;
}
