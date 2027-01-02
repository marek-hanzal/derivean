#include "pipeline-cache/service/PipelinePrewarmScheduler.hpp"

#include "device/service/GraphicsDevice.hpp"
#include "pipeline-cache/constant/PipelineCacheConstants.hpp"
#include "pipeline-cache/fn/BuildCanonicalPipelinePrewarmCatalog.hpp"
#include "threading/fn/ApplyThreadQualityOfService.hpp"
#include "threading/schema/ThreadQualityOfService.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <chrono>
#include <vector>

namespace derivean::render::pipelineCache {
namespace {

[[nodiscard]] std::size_t resolvePrewarmWorkerThreadCount(std::size_t requestedWorkerThreadCount) noexcept {
    if (requestedWorkerThreadCount > 0U) {
        return requestedWorkerThreadCount;
    }
    const std::size_t hardwareThreads = static_cast<std::size_t>(std::thread::hardware_concurrency());
    const std::size_t halfThreads = hardwareThreads / 2U;
    return std::clamp(halfThreads, minimumPrewarmWorkerThreadCount, maximumPrewarmWorkerThreadCount);
}

} // namespace

PipelinePrewarmScheduler::~PipelinePrewarmScheduler() {
    cancelAndWait();
}

bool PipelinePrewarmScheduler::start(device::GraphicsDevice& graphicsDevice, std::size_t workerThreadCount) {
    if (graphicsDevice.deviceHandle() == nullptr) {
        return false;
    }
    cancelAndWait();

    const std::scoped_lock lock(lifecycleMutex_);
    attachedGraphicsDevice_ = &graphicsDevice;
    totalPipelineCount_.store(0U, std::memory_order_relaxed);
    completedPipelineCount_.store(0U, std::memory_order_relaxed);
    failedPipelineCount_.store(0U, std::memory_order_relaxed);
    elapsedNanoseconds_.store(0U, std::memory_order_relaxed);
    completed_.store(false, std::memory_order_relaxed);
    cancelled_.store(false, std::memory_order_relaxed);
    running_.store(true, std::memory_order_release);

    graphicsDevice.registerPreShutdownHook(
        [](void* schedulerPointer) noexcept {
            static_cast<PipelinePrewarmScheduler*>(schedulerPointer)->cancelAndWait();
        },
        this);

    const std::size_t resolvedThreadCount = resolvePrewarmWorkerThreadCount(workerThreadCount);
    std::stop_token stopToken;
    {
        const std::scoped_lock stopLock(stopSourceMutex_);
        stopSource_ = std::stop_source{};
        stopToken = stopSource_.get_token();
    }
    coordinatorThread_ = std::jthread([this, &graphicsDevice, resolvedThreadCount, stopToken] {
        runCoordinator(stopToken, &graphicsDevice, resolvedThreadCount);
    });
    return true;
}

void PipelinePrewarmScheduler::joinCoordinator(bool requestStop) noexcept {
    if (requestStop) {
        std::stop_source activeStopSource;
        {
            const std::scoped_lock stopLock(stopSourceMutex_);
            activeStopSource = stopSource_;
        }
        activeStopSource.request_stop();
    }
    device::GraphicsDevice* deviceToDetach = nullptr;
    {
        const std::scoped_lock lock(lifecycleMutex_);
        if (coordinatorThread_.joinable()) {
            if (std::this_thread::get_id() == coordinatorThread_.get_id()) {
                return;
            }
            if (requestStop) {
                std::stop_source activeStopSource;
                {
                    const std::scoped_lock stopLock(stopSourceMutex_);
                    activeStopSource = stopSource_;
                }
                activeStopSource.request_stop();
            }
            coordinatorThread_.join();
        }
        deviceToDetach = attachedGraphicsDevice_;
        attachedGraphicsDevice_ = nullptr;
    }
    if (deviceToDetach != nullptr) {
        deviceToDetach->clearPreShutdownHook();
    }
}

void PipelinePrewarmScheduler::cancelAndWait() noexcept {
    joinCoordinator(true);
}

void PipelinePrewarmScheduler::waitUntilComplete() noexcept {
    joinCoordinator(false);
}

PipelineCacheTelemetry PipelinePrewarmScheduler::snapshotTelemetry(
    const device::GraphicsDevice& graphicsDevice) const noexcept {
    PipelineCacheTelemetry telemetry = graphicsDevice.pipelineCacheTelemetry();
    telemetry.prewarmTotalPipelineCount = totalPipelineCount_.load(std::memory_order_acquire);
    telemetry.prewarmCompletedPipelineCount = completedPipelineCount_.load(std::memory_order_acquire);
    telemetry.prewarmFailedPipelineCount = failedPipelineCount_.load(std::memory_order_acquire);
    telemetry.prewarmElapsedMilliseconds =
        static_cast<double>(elapsedNanoseconds_.load(std::memory_order_acquire)) * 1.0e-6;
    telemetry.prewarmRunning = running_.load(std::memory_order_acquire);
    telemetry.prewarmCompleted = completed_.load(std::memory_order_acquire);
    telemetry.prewarmCancelled = cancelled_.load(std::memory_order_acquire);
    return telemetry;
}

void PipelinePrewarmScheduler::runCoordinator(std::stop_token stopToken, device::GraphicsDevice* graphicsDevice,
                                              std::size_t workerThreadCount) {
    core::threading::applyCurrentThreadQualityOfService(core::threading::ThreadQualityOfService::Utility);
    const auto startedClock = std::chrono::steady_clock::now();

    const std::vector<PipelinePrewarmTask> tasks = buildCanonicalPipelinePrewarmCatalog(*graphicsDevice);
    totalPipelineCount_.store(static_cast<std::uint32_t>(tasks.size()), std::memory_order_release);

    if (!stopToken.stop_requested() && !tasks.empty()) {
        core::WorkQueue workQueue(workerThreadCount, core::threading::ThreadQualityOfService::Utility);
        workQueue.runBatch(tasks.size(), [&](std::size_t taskIndex) {
            if (stopToken.stop_requested()) {
                return;
            }
            const bool compiled = tasks[taskIndex].compileTask(*graphicsDevice);
            if (compiled) {
                completedPipelineCount_.fetch_add(1U, std::memory_order_acq_rel);
            } else {
                failedPipelineCount_.fetch_add(1U, std::memory_order_acq_rel);
            }
        });
    }

    const bool wasStopped = stopToken.stop_requested();
    if (!wasStopped) {
        static_cast<void>(graphicsDevice->flushBinaryPipelineCacheToDisk());
    }

    const auto finishedClock = std::chrono::steady_clock::now();
    const auto elapsedNanoseconds = static_cast<std::uint64_t>(
        std::chrono::duration_cast<std::chrono::nanoseconds>(finishedClock - startedClock).count());
    elapsedNanoseconds_.store(elapsedNanoseconds, std::memory_order_release);
    cancelled_.store(wasStopped, std::memory_order_release);
    completed_.store(!wasStopped, std::memory_order_release);
    running_.store(false, std::memory_order_release);
}

} // namespace derivean::render::pipelineCache
