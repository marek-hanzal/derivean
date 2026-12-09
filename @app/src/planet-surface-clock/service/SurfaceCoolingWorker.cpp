#include "planet-surface-clock/service/SurfaceCoolingWorker.hpp"

#include "planet-surface-clock/fn/EvaluateSurfaceCooling.hpp"
#include "threading/fn/ApplyThreadQualityOfService.hpp"

#include <utility>

namespace derivean::application {

SurfaceCoolingWorker::SurfaceCoolingWorker()
    : worker_([this](std::stop_token stop) { run(stop); }) {}

SurfaceCoolingWorker::~SurfaceCoolingWorker() {
    worker_.request_stop();
}

void SurfaceCoolingWorker::request(SurfaceCoolingRequest request) {
    {
        const std::scoped_lock lock(mutex_);
        ++revision_;
        pendingRequest_ = request;
        ready_.reset();
    }
    wake_.notify_one();
}

void SurfaceCoolingWorker::discardPending() {
    const std::scoped_lock lock(mutex_);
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
    applyCurrentThreadQualityOfService(ThreadQualityOfService::EfficiencyCore);
    std::unique_lock lock(mutex_);
    while (wake_.wait(lock, stop, [&] { return pendingRequest_.has_value(); }) && !stop.stop_requested()) {
        const auto request = *std::exchange(pendingRequest_, std::nullopt);
        const auto revision = revision_;
        lock.unlock();
        const auto result = evaluateSurfaceCooling(request);
        lock.lock();
        if (revision == revision_ && !stop.stop_requested()) {
            ready_ = SurfaceCoolingSnapshot{request.seconds, result};
        }
    }
}

} // namespace derivean::application
