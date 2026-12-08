#include "runner/fn/RunGpuSmokeBenchmark.hpp"

#include "clock/warp/OrbitalJumpPreview.hpp"
#include "device/service/GraphicsDevice.hpp"
#include "runner/fn/GpuDeviceFailureDetection.hpp"
#include "runner/fn/RunGpuContractSuites.hpp"
#include "runner/service/ScopedGpuErrorObserver.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"
#include "world/lifecycle/fn/SimulationWorldLifecycle.hpp"
#include "world/time/fn/WorldSimulationClock.hpp"

#include <SDL3/SDL_error.h>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <string>
#include <string_view>

namespace derivean::application::test {
namespace {

constexpr std::string_view liveGlobeBenchmarkName = "live-globe-benchmark";

} // namespace

GpuSmokeBenchmarkResult runPlanetBenchmark(
    render::device::GraphicsDevice& graphicsDevice,
    const GpuRunnerOperations& operations
) {
    GpuSmokeBenchmarkResult result{};
    SDL_GPUDevice* const deviceHandle = graphicsDevice.deviceHandle();
    if (deviceHandle == nullptr) {
        result.passed = false;
        result.deviceFailure = evaluateGpuFailureAfterFailedTarget(
            nullptr,
            liveGlobeBenchmarkName,
            "device-handle",
            "GPU device handle is null",
            true,
            operations
        );
        return result;
    }

    std::string failurePhase;
    std::string observedError;
    bool failureDirectlyConfirmed = false;
    {
        ScopedGpuErrorObserver errorObserver(operations.forwardObservedGpuLogs);
        SDL_ClearError();

        auto world = engine::world::createInitialSimulationWorld(42ULL);
        render::simulation::GpuSimulationEngine simulation;
        OrbitalJumpPreview preview(graphicsDevice);
        if (!preview.isReady() || !simulation.initialize(graphicsDevice, world)) {
            failurePhase = !preview.isReady() ? "initialization-preview" : "initialization-simulation";
            observedError = resolveObservedGpuError(errorObserver);
            result.passed = false;
        } else {
            constexpr std::uint32_t frameCount = 30U;
            const auto startTime = std::chrono::steady_clock::now();
            bool submittedAllFrames = true;
            for (std::uint32_t frameIndex = 0U; frameIndex < frameCount; ++frameIndex) {
                SDL_ClearError();
                SDL_GPUCommandBuffer* commandBuffer = operations.acquireCommandBuffer(deviceHandle);
                if (commandBuffer == nullptr) {
                    failurePhase = "acquire-command-buffer";
                    observedError = resolveObservedGpuError(
                        errorObserver, "SDL_AcquireGPUCommandBuffer returned null"
                    );
                    failureDirectlyConfirmed = true;
                    submittedAllFrames = false;
                    break;
                }
                const double stepSeconds = engine::world::consumeFrameSimulationDeltaSeconds(world, 1.0 / 60.0);
                SDL_ClearError();
                const bool recorded = simulation.dispatchFrameSimulation(
                    commandBuffer, world, stepSeconds, frameIndex + 1U == frameCount
                ) && preview.record(commandBuffer, simulation, world);
                if (!recorded) {
                    failurePhase = "record-frame";
                    observedError = resolveObservedGpuError(errorObserver);
                    SDL_ClearError();
                    const bool cancelled = operations.cancelCommandBuffer != nullptr
                        ? operations.cancelCommandBuffer(commandBuffer)
                        : false;
                    if (!cancelled && observedError.empty()) {
                        observedError = resolveObservedGpuError(
                            errorObserver, "SDL_CancelGPUCommandBuffer returned false"
                        );
                    }
                    simulation.trackSubmittedFence(nullptr);
                    submittedAllFrames = false;
                    break;
                }
                SDL_ClearError();
                SDL_GPUFence* fence = operations.submitCommandBufferAndAcquireFence(commandBuffer);
                if (fence == nullptr) {
                    failurePhase = "submit-command-buffer";
                    observedError = resolveObservedGpuError(
                        errorObserver, "SDL_SubmitGPUCommandBufferAndAcquireFence returned null"
                    );
                    failureDirectlyConfirmed = true;
                    simulation.trackSubmittedFence(nullptr);
                    submittedAllFrames = false;
                    break;
                }
                simulation.trackSubmittedFence(fence);
            }

            if (submittedAllFrames) {
                SDL_ClearError();
                simulation.pollCompletedReadbacks(world, true);
                const double meanFrameMilliseconds =
                    std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - startTime).count() /
                    frameCount;
                const auto& diagnostics = world.latestPlanetDiagnostics;
                const bool passed = diagnostics.completedStepCount == frameCount &&
                    std::abs(diagnostics.relativeMassDrift) < 1.0e-5 &&
                    std::abs(diagnostics.relativeEnergyBudgetDrift) < 1.0e-9;
                if (operations.emitConsoleProgress) {
                    std::printf(
                        "[gpu-tests] live globe: %.3f ms/frame (%u frames), mass drift %+.2e, energy drift %+.2e (%s)\n",
                        meanFrameMilliseconds,
                        frameCount,
                        diagnostics.relativeMassDrift,
                        diagnostics.relativeEnergyBudgetDrift,
                        passed ? "PASS" : "FAIL"
                    );
                }
                result.passed = passed;
                if (!passed) {
                    failurePhase = "readback-verification";
                    observedError = resolveObservedGpuError(errorObserver);
                }
            }
        }
    }

    if (!result.passed) {
        result.deviceFailure = evaluateGpuFailureAfterFailedTarget(
            deviceHandle,
            liveGlobeBenchmarkName,
            failurePhase,
            observedError,
            failureDirectlyConfirmed,
            operations
        );
    }
    return result;
}

GpuSmokeRunResult executeGpuSmokeRun(
    const GpuContractContext& context,
    std::span<const GpuContractSuite> suiteTable,
    const std::function<GpuSmokeBenchmarkResult(const GpuContractContext&, const GpuRunnerOperations&)>& benchmarkRunner,
    const GpuRunnerOperations& operations
) {
    GpuSmokeRunResult runResult{};
    const GpuSmokeBenchmarkResult benchmarkResult = benchmarkRunner(context, operations);
    if (benchmarkResult.deviceFailure.confirmed) {
        emitGpuDeviceFailureReport(benchmarkResult.deviceFailure, operations);
        runResult.passed = false;
        runResult.abortedByDeviceFailure = true;
        runResult.deviceFailure = benchmarkResult.deviceFailure;
        if (operations.emitConsoleProgress) {
            std::printf("[gpu-tests] OK=false | aborted=gpu-device-failure\n");
        }
        return runResult;
    }

    runResult.contractResults = executeFullGpuContractSuites(suiteTable, context, operations);
    runResult.abortedByDeviceFailure = runResult.contractResults.abortedByDeviceFailure;
    runResult.deviceFailure = runResult.contractResults.deviceFailure;
    runResult.passed = benchmarkResult.passed && runResult.contractResults.passed;
    if (operations.emitConsoleProgress) {
        std::printf("[gpu-tests] OK=%s", runResult.passed ? "true" : "false");
        printGpuContractSummary(runResult.contractResults);
        if (runResult.abortedByDeviceFailure) {
            std::printf(" | aborted=gpu-device-failure");
        }
        std::printf("\n");
    }
    return runResult;
}

bool runGpuSmokeBenchmark(render::device::GraphicsDevice& graphicsDevice, SDL_Window* window) {
    const GpuContractContext context{graphicsDevice, window};
    const GpuSmokeRunResult runResult = executeGpuSmokeRun(
        context,
        productionGpuContractSuites(),
        [](const GpuContractContext& benchmarkContext, const GpuRunnerOperations& benchmarkOperations) {
            return runPlanetBenchmark(benchmarkContext.graphicsDevice, benchmarkOperations);
        }
    );
    return runResult.passed;
}

} // namespace derivean::application::test
