#pragma once

#include "game/type/Game.hpp"
#include "sphere/type/SphereWorld.hpp"

#include <atomic>
#include <chrono>
#include <cstdint>
#include <memory>
#include <mutex>
#include <optional>
#include <string>
#include <thread>
#include <vector>

namespace derivean::app {

struct LoadProgress {
    float fraction{};
    std::string stage{"Initializing"};
    double currentYears{};
    double targetYears{};
    double etaSeconds{-1.0};
    bool active{};
};

class WorldLoader {
public:
    struct LoadedWorld {
        std::unique_ptr<Game> game;
        sim::GlobeMeshData globeMesh;
        double loadMs{};
        uint64_t seed{};
        double ageYears{};
    };

    ~WorldLoader();
    void start(uint64_t seed, double ageYears);
    void cancel();
    void discard();
    std::optional<LoadedWorld> takeIfReady();
    LoadProgress progress() const;
    void join();
    bool takeFailure();

private:
    struct Request {
        uint64_t seed;
        double ageYears;
    };

    void launchLocked(Request request);

    mutable std::mutex mutex_;
    std::optional<LoadedWorld> built_;
    std::optional<Request> pending_;
    LoadProgress progress_;
    std::chrono::steady_clock::time_point lastProgressAt_{};
    std::atomic<bool> cancel_{false};
    bool loading_{};
    bool failed_{};
    bool discarded_{};
    std::thread worker_;
    std::vector<std::shared_ptr<const sim::SpherePlanet>> checkpoints_;
};

} // namespace derivean::app
