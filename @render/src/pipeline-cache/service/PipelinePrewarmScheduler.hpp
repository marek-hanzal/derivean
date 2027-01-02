#pragma once

#include "pipeline-cache/schema/PipelineCacheTelemetry.hpp"

#include <atomic>
#include <cstddef>
#include <cstdint>
#include <mutex>
#include <stop_token>
#include <thread>

namespace derivean::render::device {
class GraphicsDevice;
}

namespace derivean::render::pipelineCache {

// Asynchronous background pipeline pre-warmer backed by core::WorkQueue with utility QoS and safe cancellation.
class PipelinePrewarmScheduler final {
  public:
    PipelinePrewarmScheduler() = default;
    ~PipelinePrewarmScheduler();

    PipelinePrewarmScheduler(const PipelinePrewarmScheduler&) = delete;
    PipelinePrewarmScheduler& operator=(const PipelinePrewarmScheduler&) = delete;

    bool start(device::GraphicsDevice& graphicsDevice, std::size_t workerThreadCount = 0U);
    void cancelAndWait() noexcept;
    void waitUntilComplete() noexcept;

    [[nodiscard]] bool isRunning() const noexcept {
        return running_.load(std::memory_order_acquire);
    }

    [[nodiscard]] bool isCompleted() const noexcept {
        return completed_.load(std::memory_order_acquire);
    }

    [[nodiscard]] bool wasCancelled() const noexcept {
        return cancelled_.load(std::memory_order_acquire);
    }

    [[nodiscard]] PipelineCacheTelemetry snapshotTelemetry(const device::GraphicsDevice& graphicsDevice) const noexcept;

  private:
    void joinCoordinator(bool requestStop) noexcept;
    void runCoordinator(std::stop_token stopToken, device::GraphicsDevice* graphicsDevice,
                        std::size_t workerThreadCount);

    mutable std::mutex lifecycleMutex_;
    mutable std::mutex stopSourceMutex_;
    std::stop_source stopSource_;
    std::jthread coordinatorThread_;
    device::GraphicsDevice* attachedGraphicsDevice_ = nullptr;

    std::atomic<std::uint32_t> totalPipelineCount_{0U};
    std::atomic<std::uint32_t> completedPipelineCount_{0U};
    std::atomic<std::uint32_t> failedPipelineCount_{0U};
    std::atomic<std::uint64_t> elapsedNanoseconds_{0U};
    std::atomic<bool> running_{false};
    std::atomic<bool> completed_{false};
    std::atomic<bool> cancelled_{false};
};

} // namespace derivean::render::pipelineCache
