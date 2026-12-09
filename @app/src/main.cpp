#include "free-surface-lab/fn/RunFreeSurfaceLab.hpp"
#include "mcp/service/McpSession.hpp"
#include "planet-surface/fn/RunPlanetSurface.hpp"
#include "preview-window/fn/RunDesktopPreview.hpp"
#include "preview-window/fn/SelectPreview.hpp"

#include <SDL3/SDL.h>
#include <SDL3/SDL_main.h>
#include <cstdio>
#include <string_view>

int main(int argumentCount, char** argumentValues) {
    const std::string_view argument = argumentCount > 1 ? argumentValues[1] : "";
    bool enableMcp = false;
    for (int argumentIndex = 1; argumentIndex < argumentCount; ++argumentIndex) {
        enableMcp |= std::string_view(argumentValues[argumentIndex]) == "--mcp";
    }
    std::string_view scene = argument;
    derivean::application::McpSession mcp;
    if (enableMcp) {
        scene = {};
        for (int argumentIndex = 1; argumentIndex < argumentCount; ++argumentIndex) {
            const std::string_view option = argumentValues[argumentIndex];
            if (option == "--mcp") continue;
            if (!scene.empty() || (option != "--surface" && option != "--free-surface-lab")) {
                std::fprintf(stderr, "[mcp] Usage: derivean --mcp [--surface | --free-surface-lab]\n");
                return 1;
            }
            scene = option;
        }
        if (!mcp.open()) {
            std::fprintf(stderr, "[mcp] Could not reserve stdin and stdout. Launch through an MCP stdio client.\n");
            return 1;
        }
    }
    auto* session = enableMcp ? &mcp : nullptr;
    const auto& preview = derivean::application::selectPreview(scene);

    if (!SDL_Init(SDL_INIT_VIDEO)) {
        std::fprintf(stderr, "[application] SDL_Init failed: %s\n", SDL_GetError());
        return 1;
    }

    SDL_Window* mainWindow = SDL_CreateWindow(
        preview.title,
        1440,
        900,
        SDL_WINDOW_RESIZABLE | SDL_WINDOW_HIGH_PIXEL_DENSITY
    );
    if (mainWindow == nullptr) {
        std::fprintf(stderr, "[application] SDL_CreateWindow failed: %s\n", SDL_GetError());
        SDL_Quit();
        return 1;
    }
    using derivean::application::Preview;
    int exitCode;
    switch (preview.kind) {
        case Preview::Surface: exitCode = derivean::application::runPlanetSurface(mainWindow, session); break;
        case Preview::FreeSurface: exitCode = derivean::application::runFreeSurfaceLab(mainWindow, session); break;
        default: exitCode = derivean::application::runDesktopPreview(mainWindow, preview); break;
    }
    SDL_DestroyWindow(mainWindow);
    SDL_Quit();
    return exitCode;
}
