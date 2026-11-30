#include "runtime/service/WorldLoader.hpp"

#include "sphere/fn/SphereQuery.hpp"
#include "threads/type/Threads.hpp"

#include <algorithm>
#include <chrono>
#include <cstdio>
#include <exception>
#include <utility>

namespace derivean::app {

WorldLoader::~WorldLoader() {
    cancel();
    join();
}

void WorldLoader::cancel() {
    cancel_.store(true, std::memory_order_relaxed);
    std::lock_guard lock(mutex_);
    pending_.reset();
    discarded_ = true;
}

void WorldLoader::join() {
    if (worker_.joinable()) worker_.join();
}

void WorldLoader::launchLocked(Request request) {
    join();
    std::shared_ptr<const sim::SpherePlanet> checkpoint;
    for (const auto& saved : checkpoints_)
        if (saved->seed == request.seed && saved->time <= request.ageYears && (!checkpoint || saved->time > checkpoint->time))
            checkpoint = saved;

    built_.reset();
    loading_ = true;
    failed_ = false;
    discarded_ = false;
    cancel_.store(false, std::memory_order_relaxed);
    const double startYears = checkpoint ? checkpoint->time : 0.0;
    progress_ = {0.0f, "Initializing", startYears, request.ageYears, -1.0, true};
    lastProgressAt_ = std::chrono::steady_clock::now();
    worker_ = std::thread([this, request, startYears, checkpoint = std::move(checkpoint)] {
        nameCallingThread("derivean-load");
        const auto start = std::chrono::steady_clock::now();
        auto prevAt = start;
        float prevFrac = 0.0f;
        double emaRate = 0.0;
        std::optional<LoadedWorld> result;
        const auto publish = [&](float frac, const char* stage, double currentYears, double targetYears) {
            const auto now = std::chrono::steady_clock::now();
            const float clamped = std::clamp(frac, 0.0f, 1.0f);
            const double elapsed = std::chrono::duration<double>(now - start).count();
            const double dt = std::chrono::duration<double>(now - prevAt).count();
            const double df = double(clamped - prevFrac);
            if (df > 1e-5 && dt > 0.05) {
                const double instRate = df / dt;
                emaRate = emaRate > 0.0 ? (0.82 * emaRate + 0.18 * instRate) : instRate;
                prevAt = now;
                prevFrac = clamped;
            }
            double eta = -1.0;
            const double progressedYears = currentYears - startYears;
            const bool pastWarmup = progressedYears >= 0.5e6 || clamped >= 0.05f;
            if (pastWarmup && elapsed >= 0.5 && clamped > 0.02f && clamped < 0.999f) {
                const double avgRate = double(clamped) / elapsed;
                const double rate = emaRate > 0.0 ? (0.65 * emaRate + 0.35 * avgRate) : avgRate;
                if (rate > 1e-6) eta = std::max(0.0, double(1.0f - clamped) / rate);
            }
            std::lock_guard lock(mutex_);
            progress_ = {clamped, stage ? stage : "", currentYears, targetYears, eta, true};
            lastProgressAt_ = now;
        };
        try {
            PlanetOptions options{};
            options.seed = request.seed;
            options.age = request.ageYears;
            auto game = std::make_unique<Game>(options, checkpoint.get(),
                [&](const NatureProgress& p) { publish(p.fraction, p.stage, p.currentYears, p.targetYears); },
                &cancel_);
            if (!cancel_.load(std::memory_order_relaxed)) {
                publish(0.97f, "Building globe mesh", request.ageYears, request.ageYears);
                sim::Workers* pool = game->nature.crew ? &*game->nature.crew : nullptr;
                auto mesh = sim::buildGlobeMesh(game->nature.sphere, pool);
                const double ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - start).count();
                if (!cancel_.load(std::memory_order_relaxed))
                    result = LoadedWorld{std::move(game), std::move(mesh), ms, request.seed, request.ageYears};
            }
        } catch (const std::exception& err) {
            std::fprintf(stderr, "[loader] Planet build failed: %s\n", err.what());
        } catch (...) {
            std::fprintf(stderr, "[loader] Planet build failed with unknown exception\n");
        }
        std::lock_guard lock(mutex_);
        const bool wasCancelled = cancel_.load(std::memory_order_relaxed);
        if (result && !wasCancelled) {
            auto saved = result->game->nature.initialGeology;
            std::erase_if(checkpoints_, [&](const auto& p) { return p->seed == saved->seed && p->time == saved->time; });
            checkpoints_.push_back(std::move(saved));
            constexpr size_t maxCheckpoints = 5;
            if (checkpoints_.size() > maxCheckpoints) checkpoints_.erase(checkpoints_.begin());
            if (!discarded_) built_ = std::move(result);
            progress_ = {1.0f, "Ready", request.ageYears, request.ageYears, 0.0, false};
        } else {
            failed_ = !discarded_ && !wasCancelled;
            progress_.active = false;
        }
        loading_ = false;
    });
}

void WorldLoader::start(uint64_t seed, double ageYears) {
    std::lock_guard lock(mutex_);
    if (loading_) {
        pending_ = Request{seed, ageYears};
        cancel_.store(true, std::memory_order_relaxed);
        return;
    }
    pending_.reset();
    launchLocked({seed, ageYears});
}

void WorldLoader::discard() {
    std::lock_guard lock(mutex_);
    pending_.reset();
    built_.reset();
    failed_ = false;
    discarded_ = true;
    if (loading_) cancel_.store(true, std::memory_order_relaxed);
}

std::optional<WorldLoader::LoadedWorld> WorldLoader::takeIfReady() {
    std::lock_guard lock(mutex_);
    if (loading_) return std::nullopt;
    if (pending_) {
        const Request next = *pending_;
        pending_.reset();
        launchLocked(next);
        return std::nullopt;
    }
    return std::exchange(built_, std::nullopt);
}

bool WorldLoader::takeFailure() {
    std::lock_guard lock(mutex_);
    return !loading_ && !pending_ && std::exchange(failed_, false);
}

LoadProgress WorldLoader::progress() const {
    std::lock_guard lock(mutex_);
    LoadProgress snapshot = progress_;
    if (snapshot.active && snapshot.etaSeconds > 0.0) {
        const double since = std::chrono::duration<double>(std::chrono::steady_clock::now() - lastProgressAt_).count();
        snapshot.etaSeconds = std::max(1.0, snapshot.etaSeconds - std::max(0.0, since));
    }
    return snapshot;
}

} // namespace derivean::app
