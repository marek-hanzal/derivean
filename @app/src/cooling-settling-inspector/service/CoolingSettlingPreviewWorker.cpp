#include "cooling-settling-inspector/service/CoolingSettlingPreviewWorker.hpp"

#include "cooling-settling-inspector/fn/ComputeCoolingSettlingPreview.hpp"
#include "threading/fn/ApplyThreadQualityOfService.hpp"

#include <utility>

namespace derivean::application::ui {

CoolingSettlingPreviewWorker::CoolingSettlingPreviewWorker(bool compareConvection)
    : compareConvection_(compareConvection), worker_([this](std::stop_token stop) { run(stop); }) {}

CoolingSettlingPreviewWorker::~CoolingSettlingPreviewWorker() {
    worker_.request_stop();
    const std::scoped_lock lock(mutex_);
    activeStop_.request_stop();
}

void CoolingSettlingPreviewWorker::request(double elapsedSeconds) {
    {
        const std::scoped_lock lock(mutex_);
        activeStop_.request_stop();
        pendingSeconds_ = elapsedSeconds;
        ready_.reset();
    }
    wake_.notify_one();
}

std::optional<CoolingSettlingPreviewResult> CoolingSettlingPreviewWorker::takeReady() {
    const std::scoped_lock lock(mutex_);
    return std::exchange(ready_, std::nullopt);
}

void CoolingSettlingPreviewWorker::run(std::stop_token lifetimeStop) {
    using namespace engine::threading;
    applyCurrentThreadQualityOfService(ThreadQualityOfService::EfficiencyCore);
    std::unique_lock lock(mutex_);
    while (wake_.wait(lock, lifetimeStop, [&] { return pendingSeconds_.has_value(); }) && !lifetimeStop.stop_requested()) {
        const double elapsedSeconds = *std::exchange(pendingSeconds_, std::nullopt);
        activeStop_ = std::stop_source{};
        const auto requestStop = activeStop_.get_token();
        lock.unlock();
        auto result = computeCoolingSettlingPreviewResult(elapsedSeconds, compareConvection_, requestStop);
        lock.lock();
        if (!requestStop.stop_requested() && !lifetimeStop.stop_requested()) {
            ready_ = std::move(result);
        }
    }
}

} // namespace derivean::application::ui
