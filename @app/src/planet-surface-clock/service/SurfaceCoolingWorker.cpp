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

void SurfaceCoolingWorker::confirmPending() noexcept {
    const std::scoped_lock lock(mutex_);
    if (pendingSession_) {
        confirmedSession_ = std::move(pendingSession_);
    }
}

void SurfaceCoolingWorker::discardPending() {
    const std::scoped_lock lock(mutex_);
    activeRequest_.request_stop();
    pendingSession_.reset();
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

    const SurfaceCoolingSession emptySession;
    std::unique_lock lock(mutex_);
    while (wake_.wait(lock, stop, [&] {
        return pendingRequest_.has_value();
    }) && !stop.stop_requested()) {
        const auto request = *std::exchange(pendingRequest_, std::nullopt);
        const auto revision = revision_;
        const auto source = pendingSession_ ? pendingSession_ : confirmedSession_;
        activeRequest_ = std::stop_source{};
        const auto cancellation = activeRequest_.get_token();
        lock.unlock();
        std::shared_ptr<SurfaceCoolingSession> candidate;

        std::optional<simulation::secularThermal::SecularThermalPlanetState> secularResult;
        const auto stepStartTime = std::chrono::steady_clock::now();
        try {
            candidate = std::make_shared<SurfaceCoolingSession>();
            secularResult = prepareSurfaceCooling(source ? *source : emptySession, *candidate, request, cancellation);
            if (!secularResult && !cancellation.stop_requested()) {
                std::fprintf(stderr, "[surface] Secular thermal step failed for target %.17g + %.17g s\n",
                             request.clock.epochSeconds, request.clock.localSeconds);
            }
        } catch (const std::exception& failure) {
            secularResult.reset();
            std::fprintf(stderr, "[surface] Cooling request failed: %s\n", failure.what());
        }
        const double computeWallMilliseconds =
            std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - stepStartTime).count();
        lock.lock();
        if (revision == revision_ && !stop.stop_requested()) {
            if (secularResult) {
                pendingSession_ = std::move(candidate);
            }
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
