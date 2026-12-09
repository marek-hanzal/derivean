#include "free-surface-lab/fn/RunFreeSurfaceLab.hpp"
#include "planet-surface/fn/RunPlanetSurface.hpp"
#include "preview-window/fn/RunDesktopPreview.hpp"
#include "preview-window/fn/SelectPreview.hpp"

#include <SDL3/SDL.h>
#include <SDL3/SDL_main.h>
#include <cstdio>
#include <string_view>

int main(int argumentCount, char** argumentValues) {
    const std::string_view argument = argumentCount > 1 ? argumentValues[1] : "";
    const auto& preview = derivean::application::selectPreview(argument);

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
        case Preview::Surface: exitCode = derivean::application::runPlanetSurface(mainWindow); break;
        case Preview::FreeSurface: exitCode = derivean::application::runFreeSurfaceLab(mainWindow); break;
        default: exitCode = derivean::application::runDesktopPreview(mainWindow, preview); break;
    }
    SDL_DestroyWindow(mainWindow);
    SDL_Quit();
    return exitCode;
}
