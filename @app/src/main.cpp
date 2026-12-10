#include "mcp/service/McpSession.hpp"
#include "planet-surface/fn/RunPlanetSurface.hpp"

#include <SDL3/SDL.h>
#include <SDL3/SDL_main.h>
#include <cstdio>
#include <string_view>

int main(int argumentCount, char** argumentValues) {
    bool enableMcp = false;
    bool surfaceSelected = false;
    for (int argumentIndex = 1; argumentIndex < argumentCount; ++argumentIndex) {
        const std::string_view option = argumentValues[argumentIndex];
        if (option == "--mcp" && !enableMcp) {
            enableMcp = true;
        } else if (option == "--surface" && !surfaceSelected) {
            surfaceSelected = true;
        } else {
            std::fprintf(stderr, "Usage: derivean [--surface] [--mcp]\n");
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
    SDL_Window* mainWindow = SDL_CreateWindow("DeRivean", 1440, 900, SDL_WINDOW_RESIZABLE | SDL_WINDOW_HIGH_PIXEL_DENSITY);
    if (mainWindow == nullptr) {
        std::fprintf(stderr, "[application] SDL_CreateWindow failed: %s\n", SDL_GetError());
        SDL_Quit();
        return 1;
    }
    const int exitCode = derivean::application::runPlanetSurface(mainWindow, enableMcp ? &mcp : nullptr);
    SDL_DestroyWindow(mainWindow);
    SDL_Quit();
    return exitCode;
}
