#pragma once

#include "game/type/Game.hpp"
#include "sphere/type/SphereWorld.hpp"

#include <cstdint>
#include <memory>
#include <mutex>
#include <optional>
#include <thread>
#include <vector>

namespace derivean::app {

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
    void discard();
    std::optional<LoadedWorld> takeIfReady();
    void join();
    bool takeFailure();

private:
    struct Request {
        uint64_t seed;
        double ageYears;
    };

    void launchLocked(Request request);

    std::mutex mutex_;
    std::optional<LoadedWorld> built_;
    std::optional<Request> pending_;
    bool loading_{};
    bool failed_{};
    bool discarded_{};
    std::thread worker_;
    std::vector<std::shared_ptr<const sim::SpherePlanet>> checkpoints_;
};

} // namespace derivean::app
