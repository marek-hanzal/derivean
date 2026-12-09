#include "planet-surface-clock/service/SurfaceCoolingWorker.hpp"

#include "planet-surface-clock/fn/EvaluateSurfaceCooling.hpp"
#include "threading/fn/ApplyThreadQualityOfService.hpp"
#include "threading/fn/PreferredNativeWorkerCount.hpp"
#include "threading/service/NativeThreadPool.hpp"

#include <cstdio>
#include <exception>

#include <utility>

namespace derivean::application {

SurfaceCoolingWorker::SurfaceCoolingWorker()
    : worker_([this](std::stop_token stop) { run(stop); }) {}

SurfaceCoolingWorker::~SurfaceCoolingWorker() {
    worker_.request_stop();
    const std::scoped_lock lock(mutex_);
    activeRequest_.request_stop();
}

void SurfaceCoolingWorker::request(SurfaceCoolingRequest request) {
    {
        const std::scoped_lock lock(mutex_);
        activeRequest_.request_stop();
        ++revision_;
        pendingRequest_ = request;
        ready_.reset();
    }
    wake_.notify_one();
}

void SurfaceCoolingWorker::discardPending() {
    const std::scoped_lock lock(mutex_);
    activeRequest_.request_stop();
    resetSession_ = true;
    ++revision_;
    pendingRequest_.reset();
    ready_.reset();
}

std::optional<SurfaceCoolingSnapshot> SurfaceCoolingWorker::takeReady() {
    const std::scoped_lock lock(mutex_);
    return std::exchange(ready_, std::nullopt);
}

void SurfaceCoolingWorker::run(std::stop_token stop) {
    using namespace engine::threading;
    applyCurrentThreadQualityOfService(ThreadQualityOfService::PerformanceCore);
    const auto performanceBudget = preferredNativeWorkerCount(ThreadQualityOfService::PerformanceCore);
    constexpr std::uint32_t independentCount = 2U;
    const bool independentOnPerformance = performanceBudget > independentCount;
    std::optional<NativeThreadPool> performanceWorkers;
    std::optional<NativeThreadPool> independentWorkers;
    try {
        performanceWorkers.emplace(ThreadQualityOfService::PerformanceCore,
            independentOnPerformance ? performanceBudget - independentCount : performanceBudget);
        independentWorkers.emplace(independentOnPerformance ?
            ThreadQualityOfService::PerformanceCore : ThreadQualityOfService::EfficiencyCore, independentCount);
    } catch (const std::exception& failure) {
        std::fprintf(stderr, "[surface] Could not initialize all cooling workers: %s\n", failure.what());
    }
    simulation::ParallelExecutor executor{};
    if (performanceWorkers) {
        executor = {&*performanceWorkers, performanceWorkers->workerCount() + 1U,
            [](void* context, std::size_t count, simulation::ParallelExecutor::Task task, void* taskContext) {
                static_cast<NativeThreadPool*>(context)->executeParallelFor(static_cast<std::uint32_t>(count),
                    [=](std::uint32_t item, std::uint32_t slot) { task(taskContext, item, slot); });
            }};
    }
    SurfaceCoolingSession session;
    std::unique_lock lock(mutex_);
    while (wake_.wait(lock, stop, [&] { return pendingRequest_.has_value(); }) && !stop.stop_requested()) {
        const auto request = *std::exchange(pendingRequest_, std::nullopt);
        const auto revision = revision_;
        const bool reset = std::exchange(resetSession_, false);
        activeRequest_ = std::stop_source{};
        const auto cancellation = activeRequest_.get_token();
        lock.unlock();
        if (reset) session = {};
        std::optional<SurfaceCoolingReadings> result;
        try {
            result = sampleSurfaceCooling(session, request, cancellation, executor, independentWorkers ? &*independentWorkers : nullptr);
        } catch (const std::exception& failure) {
            std::fprintf(stderr, "[surface] Cooling request failed: %s\n", failure.what());
        }
        lock.lock();
        if (revision == revision_ && !stop.stop_requested()) {
            ready_ = SurfaceCoolingSnapshot{request.seconds, std::move(result)};
        }
    }
}

} // namespace derivean::application
