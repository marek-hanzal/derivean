#include "planet-step/service/PlanetStepWorker.hpp"

#include "planet-step/fn/PreparePlanetSteps.hpp"
#include "threading/fn/ApplyThreadQualityOfService.hpp"

#include <utility>

namespace derivean::application {

PlanetStepWorker::PlanetStepWorker()
    : worker_([this](std::stop_token stop) {
          run(stop);
      }) {
}

PlanetStepWorker::~PlanetStepWorker() {
    discardPending();
}

void PlanetStepWorker::request(PlanetStepRequest request) {
    auto progress = std::make_shared<simulation::planet::StepProgress>();
    {
        const std::scoped_lock lock(mutex_);
        if (progress_) {
            progress_->cancelled.store(true, std::memory_order_relaxed);
        }
        progress_ = std::move(progress);
        pending_ = std::move(request);
        ready_.reset();
        finishAdmittedOnly_ = false;
    }
    wake_.notify_one();
}

void PlanetStepWorker::finishAdmittedOnly() {
    // Sticky until the next request, even if the timer resumes before publication.
    const std::scoped_lock lock(mutex_);
    finishAdmittedOnly_ = true;
}

void PlanetStepWorker::discardPending() {
    const std::scoped_lock lock(mutex_);
    if (progress_) {
        progress_->cancelled.store(true, std::memory_order_relaxed);
        progress_.reset();
    }
    pending_.reset();
    ready_.reset();
}

std::optional<double> PlanetStepWorker::pendingStepProgressFraction() const noexcept {
    // The desktop thread alone replaces this handle. The worker keeps its own
    // copy for the request, even if a reset starts another run immediately.
    if (!progress_) {
        return std::nullopt;
    }
    return progress_->fraction.load(std::memory_order_relaxed);
}

std::optional<std::vector<PlanetStepResult>> PlanetStepWorker::takeReady() {
    std::unique_lock lock(mutex_, std::try_to_lock);
    if (!lock || !ready_) {
        return std::nullopt;
    }
    const bool firstOnly = finishAdmittedOnly_;
    progress_.reset();
    auto results = std::exchange(ready_, std::nullopt);
    lock.unlock();
    if (firstOnly && results->size() > 1) {
        results->resize(1);
    }
    return results;
}

void PlanetStepWorker::run(std::stop_token stop) {
    using namespace engine::threading;
    applyCurrentThreadQualityOfService(ThreadQualityOfService::PerformanceCore);
    while (!stop.stop_requested()) {
        std::unique_lock lock(mutex_);
        if (!wake_.wait(lock, stop,
                        [&] {
                            return pending_.has_value();
                        }) ||
            stop.stop_requested()) {
            return;
        }
        auto request = std::move(*pending_);
        pending_.reset();
        const auto progress = progress_;
        lock.unlock();

        auto results = preparePlanetSteps(request, *progress);

        // Reset or replacement invalidates the entire unpublished batch.
        const std::scoped_lock publish(mutex_);
        if (progress == progress_ && !stop.stop_requested()) {
            ready_ = std::move(results);
        }
    }
}

} // namespace derivean::application
