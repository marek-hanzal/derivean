#include "planet-step/service/PlanetStepWorker.hpp"

#include "planet/fn/PlanetState.hpp"
#include "threading/fn/ApplyThreadQualityOfService.hpp"

#include <chrono>
#include <cstdio>
#include <exception>
#include <utility>

namespace derivean::application {

PlanetStepWorker::PlanetStepWorker()
    : worker_([this](std::stop_token stop) {
          run(stop);
      }) {
}

void PlanetStepWorker::request(PlanetStepRequest request) {
    {
        const std::scoped_lock lock(mutex_);
        ++revision_;
        pending_ = std::move(request);
        ready_.reset();
    }
    wake_.notify_one();
}

void PlanetStepWorker::discardPending() {
    const std::scoped_lock lock(mutex_);
    ++revision_;
    pending_.reset();
    ready_.reset();
}

std::optional<PlanetStepResult> PlanetStepWorker::takeReady() {
    const std::scoped_lock lock(mutex_);
    return std::exchange(ready_, std::nullopt);
}

void PlanetStepWorker::run(std::stop_token stop) {
    using namespace engine::threading;
    applyCurrentThreadQualityOfService(ThreadQualityOfService::PerformanceCore);
    std::unique_lock lock(mutex_);
    while (wake_.wait(lock, stop, [&] {
        return pending_.has_value();
    }) && !stop.stop_requested()) {
        const auto request = *std::exchange(pending_, std::nullopt);
        const auto revision = revision_;
        lock.unlock();
        const auto start = std::chrono::steady_clock::now();
        PlanetStepResult result{};
        try {
            result.candidate = simulation::planet::advancePlanet(request.confirmed, request.target);
        } catch (const std::exception& failure) {
            std::fprintf(stderr, "[planet] Step failed: %s\n", failure.what());
        }
        result.computeWallMilliseconds =
            std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - start).count();
        lock.lock();
        // Reset or replacement invalidates even a result computed for the same target clock.
        if (revision == revision_ && !stop.stop_requested()) {
            ready_ = std::move(result);
        }
    }
}

} // namespace derivean::application
