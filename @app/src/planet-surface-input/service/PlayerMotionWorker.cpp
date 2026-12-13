#include "planet-surface-input/service/PlayerMotionWorker.hpp"

#include "astronomy/fn/MakeInitialOrbitConfiguration.hpp"
#include "gravity/fn/GravityAt.hpp"
#include "planet-surface-input/constant/PlayerMotionBudget.hpp"
#include "surface-chunk-stream/constant/SurfaceChunkResolution.hpp"
#include "surface-explorer/constant/SurfaceExplorerSettings.hpp"

#include <cmath>
#include <cstdio>
#include <exception>
#include <stdexcept>
#include <utility>

namespace derivean::application {

namespace {

// Spend one interval at a time until the last terrain. A timed input can split even
// a single pulse. The endpoint release belongs to the old interval before support changes.
simulation::time::SimulationProgress advanceAcrossTerrains(PlayerMotionStep& step, const auto& advance) {
    using simulation::time::SimulationProgress;
    if (!simulation::time::isFiniteSimulationClock(step.target)) {
        return SimulationProgress::Rejected;
    }
    auto remaining = playerMotionStepsPerWake;
    const auto& history = step.terrainHistory;
    auto& completed = step.completedIntervals;
    while (completed < history.size()) {
        if (remaining == 0) {
            return SimulationProgress::Pending;
        }
        const auto& interval = history[completed];
        if (simulation::time::compareSimulationClocks(interval.end, step.target) > 0) {
            return SimulationProgress::Rejected;
        }
        --remaining;
        const auto progress = advance(interval.terrain, {interval.end, 1});
        if (progress == SimulationProgress::Rejected) {
            return progress;
        }
        if (progress == SimulationProgress::CaughtUp) {
            ++completed;
            const auto& next = completed == history.size() ? step.terrain : history[completed].terrain;
            engine::surfaceExplorer::reconcileSurfaceSupport(step.explorer, step.planetRadiusMeters, *interval.terrain,
                                                             *next);
        }
    }
    return advance(step.terrain, {step.target, remaining});
}

} // namespace

PlayerMotionWorker::PlayerMotionWorker()
    : worker_([this](std::stop_token stop) {
          run(stop);
      }) {
}

PlayerMotionWorker::~PlayerMotionWorker() {
    worker_.request_stop();
    requested_.release();
}

void PlayerMotionWorker::request(PlayerMotionStep step) {
    if (pending()) {
        throw std::logic_error("A player movement step is already in flight");
    }
    step_ = std::make_unique<PlayerMotionStep>(std::move(step));
    requested_.release();
}

std::unique_ptr<PlayerMotionStep> PlayerMotionWorker::takeReady() {
    if (!completed_.try_acquire()) {
        return nullptr;
    }
    return std::move(step_);
}

void PlayerMotionWorker::run(std::stop_token stop) {
    using namespace engine::surfaceExplorer;
    const double planetMassKilograms = simulation::astronomy::makeInitialOrbitConfiguration().earthMassKilograms;
    constexpr double horizonMeters =
        outerSurfaceChartExtentMeters - reanchorDistanceMeters - surfaceStreamAnchorStepMeters;
    std::weak_ptr<const SurfaceRelief> collisionTerrain;
    for (;;) {
        requested_.acquire();
        if (stop.stop_requested()) {
            return;
        }
        auto& step = *step_;
        try {
            const double radiusMeters = step.planetRadiusMeters;
            const double maximumAltitudeMeters =
                std::hypot(radiusMeters, horizonMeters) - radiusMeters - eyeHeightMeters;
            // Use the surface value for local motion, constant over a jump.
            const double surfaceGravityMetersPerSecondSquared =
                simulation::gravity::gravityAt(radiusMeters, planetMassKilograms);
            const auto advance = [&](const std::shared_ptr<const SurfaceRelief>& terrain,
                                     simulation::time::SimulationAdvance request) {
                if (collisionTerrain.lock() != terrain) {
                    collision_.invalidateTerrain();
                    collisionTerrain = terrain;
                }
                return wakeSurfaceMotion(step.motion.timeline, step.explorer, collision_, request, radiusMeters,
                                         surfaceGravityMetersPerSecondSquared, maximumAltitudeMeters, terrain.get(),
                                         step.boundary);
            };

            step.progress = advanceAcrossTerrains(step, advance);
        } catch (const std::exception& failure) {
            collision_.invalidateTerrain();
            std::fprintf(stderr, "[surface] Movement failed: %s\n", failure.what());
        }
        completed_.release();
    }
}

} // namespace derivean::application
