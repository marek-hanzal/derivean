#include "GpuContractTests.hpp"

#include "device/service/GraphicsDevice.hpp"

#include <SDL3/SDL.h>
#include <SDL3/SDL_main.h>
#include <cstdio>

int main(int argumentCount, char** argumentValues) {
    static_cast<void>(argumentCount);
    static_cast<void>(argumentValues);
    using namespace derivean;
    if (!SDL_Init(SDL_INIT_VIDEO)) {
        std::fprintf(stderr, "[archetype-instances] SDL_Init failed: %s\n", SDL_GetError());
        return 1;
    }

    SDL_Window* hiddenWindow =
        SDL_CreateWindow("DeRivean Archetype Instances GPU Verification", 1280, 720, SDL_WINDOW_HIDDEN);
    if (hiddenWindow == nullptr) {
        std::fprintf(stderr, "[archetype-instances] SDL_CreateWindow failed: %s\n", SDL_GetError());
        SDL_Quit();
        return 1;
    }

    render::device::GraphicsDevice graphicsDevice;
    if (!graphicsDevice.initialize(hiddenWindow)) {
        SDL_DestroyWindow(hiddenWindow);
        SDL_Quit();
        return 1;
    }

    const bool passed = application::test::verifyArchetypeInstancesGpu(graphicsDevice);
    graphicsDevice.shutdown();
    SDL_DestroyWindow(hiddenWindow);
    SDL_Quit();
    return passed ? 0 : 1;
}
