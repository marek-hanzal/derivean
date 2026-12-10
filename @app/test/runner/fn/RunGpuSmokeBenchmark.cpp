#include "runner/fn/RunGpuSmokeBenchmark.hpp"

#include "runner/fn/RunGpuContractSuites.hpp"

#include <cstdio>

namespace derivean::application::test {

bool runGpuSmokeBenchmark(render::device::GraphicsDevice& graphicsDevice, SDL_Window* window) {
    const auto contracts = runFullGpuContracts({graphicsDevice, window});
    std::printf("[gpu-tests] OK=%s", contracts.passed ? "true" : "false");
    printGpuContractSummary(contracts);
    std::printf("\n");
    return contracts.passed;
}

} // namespace derivean::application::test
