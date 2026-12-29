#include "runner/fn/RunGpuContractSuites.hpp"
#include "runner/fn/RunGpuSmokeBenchmark.hpp"

#include "device/service/GraphicsDevice.hpp"

#include <SDL3/SDL.h>
#include <SDL3/SDL_main.h>
#include <cstdio>
#include <cstring>

int main(int argumentCount, char** argumentValues) {
    using namespace derivean;
    const char* onlySuite = nullptr;
    for (int argumentIndex = 1; argumentIndex < argumentCount; ++argumentIndex) {
        if (std::strcmp(argumentValues[argumentIndex], "--only") == 0 && argumentIndex + 1 < argumentCount) {
            onlySuite = argumentValues[++argumentIndex];
        }
    }

    const bool offscreenOnly = onlySuite && std::strcmp(onlySuite, "voxel-terrain") == 0;
    if (!SDL_Init(SDL_INIT_VIDEO)) {
        std::fprintf(stderr, "[test-gpu] SDL_Init failed: %s\n", SDL_GetError());
        return 1;
    }

    const bool largeAuditResolutionMode = onlySuite && (std::strcmp(onlySuite, "terrain-visual-audit") == 0 ||
                                                        std::strcmp(onlySuite, "terrain-foundation-audit") == 0 ||
                                                        std::strcmp(onlySuite, "magma-ocean-crust") == 0 ||
                                                        std::strcmp(onlySuite, "archetype-showcase") == 0);
    const int hiddenWidth = largeAuditResolutionMode ? 1280 : 640;
    const int hiddenHeight = largeAuditResolutionMode ? 720 : 360;
    SDL_Window* hiddenWindow =
        offscreenOnly ? nullptr
                      : SDL_CreateWindow("DeRivean GPU Test Suite", hiddenWidth, hiddenHeight, SDL_WINDOW_HIDDEN);
    if (!offscreenOnly && hiddenWindow == nullptr) {
        std::fprintf(stderr, "[test-gpu] SDL_CreateWindow failed: %s\n", SDL_GetError());
        SDL_Quit();
        return 1;
    }

    render::device::GraphicsDevice graphicsDevice;
    if (!graphicsDevice.initialize(hiddenWindow)) {
        if (hiddenWindow) {
            SDL_DestroyWindow(hiddenWindow);
        }
        SDL_Quit();
        return 1;
    }

    const bool passed = onlySuite != nullptr
                            ? application::test::runSelectedGpuContract(onlySuite, {graphicsDevice, hiddenWindow})
                            : application::test::runGpuSmokeBenchmark(graphicsDevice, hiddenWindow);
    graphicsDevice.shutdown();
    if (hiddenWindow) {
        SDL_DestroyWindow(hiddenWindow);
    }
    SDL_Quit();
    return passed ? 0 : 1;
}
