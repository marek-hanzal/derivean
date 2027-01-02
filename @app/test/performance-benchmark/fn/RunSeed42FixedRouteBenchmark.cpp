#include "performance-benchmark/fn/RunSeed42FixedRouteBenchmark.hpp"

#include "desktop/fn/DrawDesktop.hpp"
#include "desktop/schema/DesktopScene.hpp"
#include "device/fn/GpuCommandCounters.hpp"
#include "device/service/GraphicsDevice.hpp"
#include "frame-arena/service/ThreadLocalFrameArena.hpp"
#include "frame-capture/service/PresentedFrame.hpp"
#include "performance-benchmark/constant/BenchmarkRouteConstants.hpp"
#include "performance-benchmark/fn/PrepareSeed42BenchmarkScene.hpp"
#include "performance-benchmark/fn/SummarizeBenchmarkSamples.hpp"
#include "performance-benchmark/schema/BenchmarkFrameSample.hpp"
#include "performance-benchmark/service/FrameAllocationCounter.hpp"
#include "resource/fn/ApplicationBuildMetadata.hpp"
#include "threading/fn/ApplyThreadQualityOfService.hpp"
#include "ui/service/DiagnosticHud.hpp"

#include <SDL3/SDL_gpu.h>
#include <algorithm>
#include <chrono>
#include <cstddef>
#include <cstdint>
#include <string>
#include <vector>

namespace derivean::application::benchmark {
namespace {

[[nodiscard]] std::string currentPlatformKey() {
#if defined(__APPLE__) && defined(__aarch64__)
    return "macosx-arm64";
#elif defined(_WIN32) && defined(_M_X64)
    return "windows-x64";
#elif defined(__linux__) && defined(__x86_64__)
    return "linux-x64";
#else
    return "unknown";
#endif
}

void updatePeakVideoMemorySnapshot(const DesktopScene& scene, const render::device::GraphicsDevice& graphicsDevice,
                                   const PresentedFrame& presentedFrame, BenchmarkReport& reportInOut) noexcept {
    const render::world::PlanetSurfaceGpuMemoryBreakdown surfaceBreakdown =
        scene.surfaceRenderer.allocatedGpuBytesBreakdown();
    const std::size_t spaceSkyBytes = scene.skyTextures.allocatedGpuBytes();
    const std::size_t thermalGlobeBytes = scene.globeBuffers.allocatedGpuBytes();
    const std::size_t framebufferTargetBytes =
        graphicsDevice.depthTargetAllocatedGpuBytes() + presentedFrame.allocatedGpuBytes();
    const std::size_t totalGpuBytes =
        surfaceBreakdown.totalBytes() + spaceSkyBytes + thermalGlobeBytes + framebufferTargetBytes;
    if (totalGpuBytes >= reportInOut.peakVideoMemoryBytes) {
        reportInOut.peakVideoMemoryBytes = totalGpuBytes;
        reportInOut.surfaceGpuMemoryBreakdown = surfaceBreakdown;
        reportInOut.spaceSkyGpuBytes = spaceSkyBytes;
        reportInOut.thermalGlobeGpuBytes = thermalGlobeBytes;
        reportInOut.framebufferTargetGpuBytes = framebufferTargetBytes;
    }
}

} // namespace

std::expected<BenchmarkReport, std::string> runSeed42FixedRouteBenchmark(const BenchmarkConfiguration& configuration) {
    core::threading::applyCurrentThreadQualityOfService(core::threading::ThreadQualityOfService::PerformanceCore);

    render::device::GraphicsDevice graphicsDevice;
    if (!graphicsDevice.initialize(nullptr)) {
        return std::unexpected("Failed initializing headless SDL_GPU GraphicsDevice.");
    }

    const char* rawDriverName = SDL_GetGPUDeviceDriver(graphicsDevice.deviceHandle());
    BenchmarkReport report{};
    report.schemaVersion = benchmarkReportSchemaVersion;
    report.benchmarkName = std::string(benchmarkCanonicalName);
    report.gitRevision = std::string(applicationBuildCommitShortHash());
    report.platformKey = currentPlatformKey();
    report.gpuDriverName = rawDriverName != nullptr ? std::string(rawDriverName) : std::string("unknown");
    report.configuration = configuration;

    {
        ui::DiagnosticHud desktopHud;
        if (!desktopHud.initialize(graphicsDevice, configuration.resolutionWidthPixels,
                                   configuration.resolutionHeightPixels, 1.0f, false, false)) {
            graphicsDevice.shutdown();
            return std::unexpected("Failed initializing headless DiagnosticHud.");
        }

        DesktopScene scene;
        desktopHud.bindPlanet(scene.planet);
        PresentedFrame presentedFrame;
        const auto failAndCleanup = [&](std::string message) -> std::expected<BenchmarkReport, std::string> {
            scene.releaseRenderResources();
            graphicsDevice.shutdown();
            return std::unexpected(std::move(message));
        };

        auto preparedScene = prepareAndWarmupSeed42BenchmarkScene(graphicsDevice, desktopHud, presentedFrame, scene,
                                                                  configuration, report);
        if (!preparedScene) {
            return failAndCleanup(std::move(preparedScene.error()));
        }

        std::vector<BenchmarkFrameSample> samples;
        samples.reserve(configuration.measuredFrameCount);

        double activeCruiseSpeedMetersPerSecond = 18.0;
        const auto measuredStarted = std::chrono::steady_clock::now();
        for (std::uint32_t frameIndex = 0U; frameIndex < configuration.measuredFrameCount; ++frameIndex) {
            const RouteSegmentStep routeStep =
                evaluateFixedRouteStep(frameIndex, configuration.measuredFrameCount, preparedScene->initialYawRadians);

            engine::frameArena::resetCurrentThreadFrameArena();
            render::device::resetCurrentThreadGpuCommandCounters();
            beginFrameAllocationMeasurement();
            const auto cpuFrameStarted = std::chrono::steady_clock::now();

            if (routeStep.cruiseSpeedMetersPerSecond != activeCruiseSpeedMetersPerSecond) {
                if (auto speedResult = scene.planet.setSurfaceCruiseSpeed(routeStep.cruiseSpeedMetersPerSecond);
                    !speedResult) {
                    static_cast<void>(finishFrameAllocationMeasurement());
                    return failAndCleanup("Benchmark cruise speed update failed: " + speedResult.error());
                }
                activeCruiseSpeedMetersPerSecond = routeStep.cruiseSpeedMetersPerSecond;
            }
            if (auto orientResult = scene.planet.setSurfaceOrientation(routeStep.yawRadians, routeStep.pitchRadians);
                !orientResult) {
                static_cast<void>(finishFrameAllocationMeasurement());
                return failAndCleanup("Benchmark orientation update failed: " + orientResult.error());
            }
            if (auto liveStep = scene.planet.stepSurfaceLiveTime(benchmarkRouteStepDeltaSeconds); !liveStep) {
                static_cast<void>(finishFrameAllocationMeasurement());
                return failAndCleanup("Benchmark live-time step failed: " + liveStep.error());
            }
            if (auto motionStep = scene.planet.stepSurfaceMotion(routeStep.motion, benchmarkRouteStepDeltaSeconds);
                !motionStep) {
                static_cast<void>(finishFrameAllocationMeasurement());
                return failAndCleanup("Benchmark motion step failed: " + motionStep.error());
            }

            const DesktopFrameResult drawResult = drawDesktop(graphicsDevice, desktopHud, &presentedFrame, &scene);
            const auto cpuFrameFinished = std::chrono::steady_clock::now();
            const FrameAllocationSnapshot frameAllocations = finishFrameAllocationMeasurement();
            const render::device::GpuCommandCounters gpuCounters =
                render::device::readCurrentThreadGpuCommandCounters();

            if (drawResult != DesktopFrameResult::Complete) {
                return failAndCleanup("Measured benchmark drawDesktop frame did not complete.");
            }

            SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
            const auto gpuFrameFinished = std::chrono::steady_clock::now();

            const auto submittedTimestamp = (presentedFrame.identity().has_value() &&
                                             presentedFrame.identity()->commandBufferSubmittedTimestamp.has_value())
                                                ? *presentedFrame.identity()->commandBufferSubmittedTimestamp
                                                : cpuFrameFinished;
            const double cpuMilliseconds =
                std::chrono::duration<double, std::milli>(cpuFrameFinished - cpuFrameStarted).count();
            const double gpuMilliseconds =
                std::max(0.0, std::chrono::duration<double, std::milli>(gpuFrameFinished - submittedTimestamp).count());

            updatePeakVideoMemorySnapshot(scene, graphicsDevice, presentedFrame, report);
            samples.push_back(BenchmarkFrameSample{
                .cpuMilliseconds = cpuMilliseconds,
                .cpuEncodeMilliseconds = scene.surfaceRenderer.lastGpuEncodeMilliseconds(),
                .gpuMilliseconds = gpuMilliseconds,
                .drawCallCount = gpuCounters.drawCallCount,
                .allocations = frameAllocations,
                .segmentIndex = routeStep.segmentIndex,
            });
        }
        report.measuredWallMilliseconds =
            std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - measuredStarted).count();

        summarizeSamplesIntoReport(samples, report);
        scene.releaseRenderResources();
    }
    graphicsDevice.shutdown();
    return report;
}

} // namespace derivean::application::benchmark
