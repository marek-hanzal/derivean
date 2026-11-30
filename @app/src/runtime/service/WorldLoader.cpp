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
    join();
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
    worker_ = std::thread([this, request, checkpoint = std::move(checkpoint)] {
        nameCallingThread("derivean-load");
        const auto start = std::chrono::steady_clock::now();
        std::optional<LoadedWorld> result;
        try {
            PlanetOptions options{};
            options.seed = request.seed;
            options.age = request.ageYears;
            auto game = std::make_unique<Game>(options, checkpoint.get());
            sim::Workers* pool = game->nature.crew ? &*game->nature.crew : nullptr;
            auto mesh = sim::buildGlobeMesh(game->nature.sphere, pool);
            const double ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - start).count();
            result = LoadedWorld{std::move(game), std::move(mesh), ms, request.seed, request.ageYears};
        } catch (const std::exception& err) {
            std::fprintf(stderr, "[loader] Planet build failed: %s\n", err.what());
        } catch (...) {
            std::fprintf(stderr, "[loader] Planet build failed with unknown exception\n");
        }
        std::lock_guard lock(mutex_);
        if (result) {
            auto saved = result->game->nature.initialGeology;
            std::erase_if(checkpoints_, [&](const auto& p) { return p->seed == saved->seed && p->time == saved->time; });
            checkpoints_.push_back(std::move(saved));
            constexpr size_t maxCheckpoints = 5;
            if (checkpoints_.size() > maxCheckpoints) checkpoints_.erase(checkpoints_.begin());
            if (!discarded_) built_ = std::move(result);
        } else {
            failed_ = !discarded_;
        }
        loading_ = false;
    });
}

void WorldLoader::start(uint64_t seed, double ageYears) {
    std::lock_guard lock(mutex_);
    if (loading_) {
        pending_ = Request{seed, ageYears};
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

} // namespace derivean::app
