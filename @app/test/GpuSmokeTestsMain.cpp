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
    bool runFastMode = false;
    for (int argumentIndex = 1; argumentIndex < argumentCount; ++argumentIndex) {
        if (std::strcmp(argumentValues[argumentIndex], "--fast") == 0) {
            runFastMode = true;
        } else if (std::strcmp(argumentValues[argumentIndex], "--only") == 0) {
            if (argumentIndex + 1 >= argumentCount) {
                std::fprintf(stderr, "[test-gpu] missing suite name after --only\n");
                return 1;
            }
            onlySuite = argumentValues[++argumentIndex];
        }
    }

    if (!SDL_Init(SDL_INIT_VIDEO)) {
        std::fprintf(stderr, "[test-gpu] SDL_Init failed: %s\n", SDL_GetError());
        return 1;
    }

    SDL_Window* hiddenWindow = SDL_CreateWindow("DeRivean GPU Test Suite", 640, 360, SDL_WINDOW_HIDDEN);
    if (hiddenWindow == nullptr) {
        std::fprintf(stderr, "[test-gpu] SDL_CreateWindow failed: %s\n", SDL_GetError());
        SDL_Quit();
        return 1;
    }

    render::device::GraphicsDevice graphicsDevice;
    if (!graphicsDevice.initialize(hiddenWindow)) {
        SDL_DestroyWindow(hiddenWindow);
        SDL_Quit();
        return 1;
    }

    const char* selector = runFastMode ? "fast" : onlySuite;
    const bool passed = selector != nullptr
        ? application::test::runSelectedGpuContract(selector, {graphicsDevice, hiddenWindow})
        : application::test::runGpuSmokeBenchmark(graphicsDevice, hiddenWindow);
    graphicsDevice.shutdown();
    SDL_DestroyWindow(hiddenWindow);
    SDL_Quit();
    return passed ? 0 : 1;
}
