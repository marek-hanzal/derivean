#include "runtime/service/SimThread.hpp"
#include "threads/type/Threads.hpp"

namespace derivean::app {

SimThread::~SimThread() {
    stop();
}

void SimThread::start(std::unique_ptr<derivean::Game> game) {
    stop();
    if (!game) return;
    game_ = std::move(game);
    {
        std::lock_guard lock(mu_);
        stopping_ = false;
        hasPending_ = false;
        busy_ = false;
        completed_.reset();
    }
    worker_ = std::thread([this] { loop(); });
}

void SimThread::stop() {
    if (worker_.joinable()) {
        {
            std::lock_guard lock(mu_);
            stopping_ = true;
            hasPending_ = false;
        }
        cvWork_.notify_all();
        worker_.join();
    }
    completed_.reset();
    game_.reset();
}

void SimThread::submit(const derivean::Command& cmd, bool wantInspect) {
    if (!worker_.joinable()) return;
    {
        std::unique_lock lock(mu_);
        cvDone_.wait(lock, [this] { return stopping_ || (!busy_ && !hasPending_); });
        if (stopping_) return;
        pendingCmd_ = cmd;
        pendingInspect_ = wantInspect;
        hasPending_ = true;
        busy_ = true;
    }
    cvWork_.notify_one();
}

std::optional<SimStepResult> SimThread::takeCompleted(bool waitIfBusy) {
    std::unique_lock lock(mu_);
    if (waitIfBusy) {
        cvDone_.wait(lock, [this] { return stopping_ || completed_.has_value() || (!busy_ && !hasPending_); });
    }
    if (!completed_.has_value()) return std::nullopt;
    std::optional<SimStepResult> out = std::move(completed_);
    completed_.reset();
    return out;
}

void SimThread::loop() {
    derivean::nameCallingThread("derivean-sim");
    derivean::favourCallingThread();
    std::unique_lock lock(mu_);
    while (true) {
        cvWork_.wait(lock, [this] { return stopping_ || hasPending_; });
        if (stopping_) return;
        const derivean::Command cmd = pendingCmd_;
        const bool wantInspect = pendingInspect_;
        hasPending_ = false;
        lock.unlock();

        SimStepResult res{};
        res.frame = std::make_unique<derivean::Frame>(derivean::advance(*game_, cmd));
        if (wantInspect) {
            res.inspection = derivean::inspect(*game_, res.frame->eye[0], res.frame->eye[2]);
        }
        res.flying = game_->flying;
        res.anchorUp = game_->anchor.up;
        res.globe.planet = game_->nature.planetSnapshot;
        res.globe.storms = game_->nature.sphere.air.storms;
        res.globe.activeEvents = game_->nature.sphere.activeEvents;
        res.globe.activeImpacts = game_->nature.sphere.activeImpacts;

        lock.lock();
        completed_ = std::move(res);
        busy_ = false;
        cvDone_.notify_all();
    }
}

} // namespace derivean::app
