#pragma once

#include "runner/type/GpuContractContext.hpp"
#include "runner/type/GpuContractSuite.hpp"
#include "runner/type/GpuRunnerOperations.hpp"
#include "runner/type/GpuSmokeBenchmarkResult.hpp"
#include "runner/type/GpuSmokeRunResult.hpp"

#include <functional>
#include <span>

struct SDL_Window;

namespace derivean::render::device { class GraphicsDevice; }

namespace derivean::application::test {

GpuSmokeBenchmarkResult runPlanetBenchmark(
    render::device::GraphicsDevice& graphicsDevice,
    const GpuRunnerOperations& operations = {}
);

GpuSmokeRunResult executeGpuSmokeRun(
    const GpuContractContext& context,
    std::span<const GpuContractSuite> suiteTable,
    const std::function<GpuSmokeBenchmarkResult(const GpuContractContext&, const GpuRunnerOperations&)>& benchmarkRunner,
    const GpuRunnerOperations& operations = {}
);

bool runGpuSmokeBenchmark(render::device::GraphicsDevice& graphicsDevice, SDL_Window* window);

} // namespace derivean::application::test
