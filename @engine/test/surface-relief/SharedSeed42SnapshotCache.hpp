#pragma once

#include "planet-run/service/PlanetRun.hpp"

#include <chrono>
#include <cstdint>
#include <cstdio>
#include <memory>
#include <thread>

namespace derivean::engine::test {

// Process-scoped cached Seed-42 L=4 evolved snapshot (15 Myr) shared across regionalCascade and unifiedRelief test
// suites so running both suites together stays well inside the <= 30 s verification budget.
[[nodiscard]] inline std::shared_ptr<const planetRun::Snapshot> acquireSharedSeed42EvolvedSnapshot() {
    static const std::shared_ptr<const planetRun::Snapshot> cached =
        []() -> std::shared_ptr<const planetRun::Snapshot> {
        planetRun::PlanetRun run{};
        planetRun::Configuration configuration{};
        configuration.seed = 42U;
        configuration.surfaceRefinements = 4U;
        configuration.stepCount = 4568U;
        configuration.targetStep = 10U;
        configuration.mixingAmplitude = 0.05;
        if (!run.start(configuration)) {
            return nullptr;
        }
        for (int iteration = 0; iteration < 18000; ++iteration) {
            const auto status = run.read();
            if (status.phase == planetRun::Phase::paused && status.snapshot && status.snapshot->sample) {
                return status.snapshot;
            }
            if (status.phase == planetRun::Phase::failed) {
                std::fprintf(stderr, "[shared-seed42] Failed building 15 Myr snapshot: %s\n", status.error.c_str());
                return nullptr;
            }
            std::this_thread::sleep_for(std::chrono::milliseconds(5));
        }
        return nullptr;
    }();
    return cached;
}

} // namespace derivean::engine::test
