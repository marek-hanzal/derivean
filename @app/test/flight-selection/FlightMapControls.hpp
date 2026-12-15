#pragma once
#include "calculation-acceptance/Expect.hpp"
#include "planet/service/PlanetControl.hpp"
#include <chrono>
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

inline PlanetControl::Frame submit(PlanetControl& planet) {
    const auto frame = planet.prepare().value();
    engine::test::require(planet.publish(frame).has_value() && planet.presented() == frame.get(),
                          "frame was not submitted");
    return frame;
}

inline PlanetControl::Frame prepareArrival(PlanetControl& planet) {
    planet.requestSurfaceFlight().value();
    PlanetControl::Frame candidate;
    until("No complete map destination", [&] {
        candidate = planet.prepare().value();
        const auto& request = *planet.surfaceFlight();
        engine::test::require(request.error.empty(), request.error);
        return request.arrival != nullptr;
    });
    return candidate;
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
