#include "planet-surface-clock/service/SurfaceCoolingWorker.hpp"

#include "planet-surface-clock/fn/EvaluateSurfaceCooling.hpp"
#include "threading/fn/ApplyThreadQualityOfService.hpp"

#include <chrono>
#include <cstdio>
#include <exception>
#include <utility>

namespace derivean::application {

SurfaceCoolingWorker::SurfaceCoolingWorker()
    : worker_([this](std::stop_token stop) {
          run(stop);
      }) {
}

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

    SurfaceCoolingSession session;
    std::unique_lock lock(mutex_);
    while (wake_.wait(lock, stop, [&] {
        return pendingRequest_.has_value();
    }) && !stop.stop_requested()) {
        const auto request = *std::exchange(pendingRequest_, std::nullopt);
        const auto revision = revision_;
        const bool reset = std::exchange(resetSession_, false);
        activeRequest_ = std::stop_source{};
        const auto cancellation = activeRequest_.get_token();
        lock.unlock();
        if (reset) {
            session = {};
        }

        std::optional<simulation::secularThermal::SecularThermalPlanetState> secularResult;
        const auto stepStartTime = std::chrono::steady_clock::now();
        try {
            secularResult = sampleSurfaceCooling(session, request, cancellation);
            if (!secularResult && !cancellation.stop_requested()) {
                std::fprintf(stderr, "[surface] Secular thermal step failed for target %.17g + %.17g s\n",
                             request.clock.epochSeconds, request.clock.localSeconds);
            }
        } catch (const std::exception& failure) {
            session = {};
            secularResult.reset();
            std::fprintf(stderr, "[surface] Cooling request failed: %s\n", failure.what());
        }
        const double computeWallMilliseconds =
            std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - stepStartTime).count();
        lock.lock();
        if (revision == revision_ && !stop.stop_requested()) {
            ready_ = SurfaceCoolingSnapshot{
                request.clock,
                std::move(secularResult),
                computeWallMilliseconds,
                request.worldRunIdentifier,
            };
        }
    }
}

} // namespace derivean::application
