#pragma once
#include "calculation-acceptance/Expect.hpp"
#include "planet/service/PlanetControl.hpp"
#include <atomic>
#include <chrono>
#include <future>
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
    std::promise<void> releaseSignal;
    std::shared_future<void> ready = releaseSignal.get_future();
    std::atomic<bool> entered = false, expired = false;
    std::stop_token cancellation;
    std::weak_ptr<const render::FlightTerrain> appearance;

    void hold(std::stop_token token = {}) {
        if (!entered) {
            cancellation = token;
            entered = true;
        }
        if (ready.wait_for(std::chrono::seconds(10)) != std::future_status::ready) {
            expired = true;
            throw std::runtime_error("Flight worker timed out after 10 s");
        }
    }

    bool started() const {
        engine::test::require(!expired, "Flight worker timed out before release after 10 s");
        return entered;
    }

    bool cancelled() const {
        return started() && cancellation.stop_requested();
    }

    void open() {
        if (ready.wait_for(std::chrono::seconds(0)) != std::future_status::ready) {
            releaseSignal.set_value();
        }
    }

    void release() {
        open();
        engine::test::require(!expired, "Flight worker timed out during release after 10 s");
    }
};

inline LocalTerrainControl::CoverageBuilder blockCoverage(std::uint64_t step, Gate& current, Gate* next = nullptr) {
    return [step, &current, next](const auto& source, const auto* previous, std::stop_token stop) {
        if (source.revision.time.step == step) {
            current.hold(stop);
        } else if (next && source.revision.time.step == step + 1) {
            next->hold(stop);
        }
        return engine::terrainDetail::buildCoverage(source, previous, stop);
    };
}

struct Appearance {
    std::atomic<Gate*> next = nullptr;

    auto operator()(const auto&... arguments) {
        auto* gate = next.exchange(nullptr);
        auto result = render::prepareFlightTerrain(arguments...);
        if (gate) {
            if (result) {
                gate->appearance = *result;
            }
            gate->hold();
        }
        return result;
    }
};

// Declare after PlanetControl so an assertion releases both workers before the stream joins them.
struct ReleaseOnExit {
    Gate& first;
    Gate* second = nullptr;

    ~ReleaseOnExit() {
        first.open();
        if (second) {
            second->open();
        }
    }
};

inline bool sameMarker(const LocalTerrainFrame& frame, const LocalTerrainFrame& original) {
    return frame.snapshot == original.snapshot && frame.selection && frame.reading && original.selection &&
           original.reading && frame.selection->voxel == original.selection->voxel &&
           frame.reading->positionMeters == original.reading->positionMeters;
}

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
