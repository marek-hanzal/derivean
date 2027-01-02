#include "runner/fn/RunGpuContractSuites.hpp"
#include "runner/fn/RunGpuSmokeBenchmark.hpp"

#include "device/service/GraphicsDevice.hpp"
#include "pipeline-cache/fn/PipelineCacheHashing.hpp"

#include <SDL3/SDL.h>
#include <SDL3/SDL_main.h>
#include <array>
#include <chrono>
#include <cstddef>
#include <cstdio>
#include <cstring>
#include <exception>
#include <filesystem>
#include <string>
#include <system_error>

namespace {

int runGpuSmokeTestProcess(int argumentCount, char** argumentValues) {
    using namespace derivean;
    std::array<const char*, 32U> onlySuites{};
    std::size_t onlySuiteCount = 0U;
    for (int argumentIndex = 1; argumentIndex < argumentCount; ++argumentIndex) {
        if (std::strcmp(argumentValues[argumentIndex], "--only") == 0 && argumentIndex + 1 < argumentCount &&
            onlySuiteCount < onlySuites.size()) {
            onlySuites[onlySuiteCount++] = argumentValues[++argumentIndex];
        }
    }

    const bool offscreenOnly = onlySuiteCount == 1U && std::strcmp(onlySuites[0U], "voxel-terrain") == 0;
    if (!SDL_Init(SDL_INIT_VIDEO)) {
        std::fprintf(stderr, "[test-gpu] SDL_Init failed: %s\n", SDL_GetError());
        return 1;
    }

    bool largeAuditResolutionMode = false;
    for (std::size_t suiteIndex = 0U; suiteIndex < onlySuiteCount; ++suiteIndex) {
        const char* suite = onlySuites[suiteIndex];
        if (std::strcmp(suite, "terrain-visual-audit") == 0 || std::strcmp(suite, "terrain-foundation-audit") == 0 ||
            std::strcmp(suite, "archetype-showcase") == 0 || std::strcmp(suite, "gpu-surfels") == 0 ||
            std::strcmp(suite, "terrain-polish") == 0) {
            largeAuditResolutionMode = true;
        }
    }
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

    const auto uniqueTestToken =
        static_cast<unsigned long long>(std::chrono::steady_clock::now().time_since_epoch().count());
    const std::filesystem::path isolatedPipelineCacheDirectory =
        std::filesystem::temp_directory_path() /
        ("derivean-gpu-tests-pipeline-cache-" + std::to_string(uniqueTestToken));

    struct ScopedIsolatedPipelineCacheDirectory {
        std::filesystem::path directoryPath;

        explicit ScopedIsolatedPipelineCacheDirectory(std::filesystem::path directory)
            : directoryPath(std::move(directory)) {
            derivean::render::pipelineCache::setProcessDefaultPipelineCacheDirectoryOverride(directoryPath);
        }

        ~ScopedIsolatedPipelineCacheDirectory() {
            derivean::render::pipelineCache::setProcessDefaultPipelineCacheDirectoryOverride(std::nullopt);
            std::error_code removeError;
            std::filesystem::remove_all(directoryPath, removeError);
        }
    } isolatedCacheGuard(isolatedPipelineCacheDirectory);

    render::device::GraphicsDevice graphicsDevice;
    if (!graphicsDevice.initialize(hiddenWindow)) {
        if (hiddenWindow) {
            SDL_DestroyWindow(hiddenWindow);
        }
        SDL_Quit();
        return 1;
    }

    bool passed = true;
    if (onlySuiteCount > 0U) {
        for (std::size_t suiteIndex = 0U; suiteIndex < onlySuiteCount; ++suiteIndex) {
            passed &= application::test::runSelectedGpuContract(onlySuites[suiteIndex], {graphicsDevice, hiddenWindow});
        }
    } else {
        passed = application::test::runGpuSmokeBenchmark(graphicsDevice, hiddenWindow);
    }
    graphicsDevice.shutdown();
    if (hiddenWindow) {
        SDL_DestroyWindow(hiddenWindow);
    }
    SDL_Quit();
    return passed ? 0 : 1;
}

} // namespace

int main(int argumentCount, char** argumentValues) {
    try {
        return runGpuSmokeTestProcess(argumentCount, argumentValues);
    } catch (const std::exception& failure) {
        std::fprintf(stderr, "[test-gpu] Unhandled exception: %s\n", failure.what());
        return 1;
    } catch (...) {
        std::fprintf(stderr, "[test-gpu] Unhandled unknown exception.\n");
        return 1;
    }
}
