#pragma once
#include "calculation-acceptance/Expect.hpp"
#include "planet/service/PlanetControl.hpp"
#include <chrono>
#include <condition_variable>
#include <mutex>
#include <stop_token>
#include <thread>

namespace derivean::application::test::flightMap {
inline void until(const char* stage, auto action) {
    using namespace std::chrono_literals;
    const auto deadline = std::chrono::steady_clock::now() + 30s;
    while (!action()) {
        engine::test::require(std::chrono::steady_clock::now() < deadline, stage);
        std::this_thread::sleep_for(1ms);
    }
}

inline void awaitStep(const PlanetControl& planet, std::uint64_t step) {
    until("missing physical commit while changing view", [&] {
        const auto status = planet.read();
        engine::test::require(status.phase != engine::planetRun::Phase::failed, status.error);
        return status.phase == engine::planetRun::Phase::paused && status.snapshot &&
               status.snapshot->sample->time.step == step;
    });
}

struct Gate {
    void hold(std::stop_token token = {}) {
        using namespace std::chrono_literals;
        std::unique_lock lock(mutex);
        if (!entered) {
            cancellation = token;
            entered = true;
        }
        if (!changed.wait_for(lock, 10s, [&] {
                return released;
            })) {
            expired = true;
            throw std::runtime_error("Flight worker timed out after 10 s");
        }
    }

    bool started() {
        const std::lock_guard lock(mutex);
        engine::test::require(!expired, "Flight worker timed out before release after 10 s");
        return entered;
    }

    bool cancelled() {
        const std::lock_guard lock(mutex);
        return cancellation.stop_requested();
    }

    void open() {
        const std::lock_guard lock(mutex);
        released = true;
        changed.notify_all();
    }

    void release() {
        open();
        const std::lock_guard lock(mutex);
        engine::test::require(!expired, "Flight worker timed out during release after 10 s");
    }

    std::mutex mutex;
    std::condition_variable changed;
    std::stop_token cancellation;
    bool entered = false;
    bool released = false;
    bool expired = false;
};

// Declare after PlanetControl so an assertion releases both workers before the stream joins them.
struct ReleaseOnExit {
    Gate& first;
    Gate& second;

    ~ReleaseOnExit() {
        first.open();
        second.open();
    }
};

inline PlanetControl::Frame submit(PlanetControl& planet) {
    const auto frame = planet.prepare().value();
    engine::test::require(planet.publish(frame).has_value() && planet.presented() == frame.get(),
                          "frame was not submitted");
    return frame;
}

inline LocalTerrainControl::Frame departure(PlanetControl& planet) {
    planet.start({42, 0, 14'415'511'680'000'000, 0}).value();
    awaitStep(planet, 0);
    planet.resizeViewport(1088, 900, 1);
    submit(planet);
    planet.pick(0.5, 0.5).value();
    planet.enterFlight().value();
    planet.moveFlight({.speedDoublings = 10}).value();
    until("initial flight did not settle", [&] {
        planet.pumpLocalTerrain();
        return planet.localTerrain()->phase == LocalTerrainPhase::ready;
    });
    submit(planet);
    planet.pickLocalTerrain(0.5, 0.5).value();
    const auto initial = submit(planet)->localTerrain;
    engine::test::require(initial->selection && initial->reading && initial->appearance, "missing submitted marker");
    return initial;
}
} // namespace derivean::application::test::flightMap
