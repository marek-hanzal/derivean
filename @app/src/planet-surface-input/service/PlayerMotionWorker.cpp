#include "planet-surface-input/service/PlayerMotionWorker.hpp"

#include "gravity/constant/StandardGravity.hpp"
#include "planet/constant/PlanetConstants.hpp"
#include "surface-chunk-stream/constant/SurfaceChunkResolution.hpp"
#include "surface-explorer/constant/SurfaceExplorerSettings.hpp"

#include <cmath>
#include <cstdio>
#include <exception>
#include <stdexcept>
#include <utility>

namespace derivean::application {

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
    constexpr double radiusMeters = simulation::planet::planetReferenceRadiusMeters;
    constexpr double horizonMeters =
        outerSurfaceChartExtentMeters - reanchorDistanceMeters - surfaceStreamAnchorStepMeters;
    const double maximumAltitudeMeters = std::hypot(radiusMeters, horizonMeters) - radiusMeters - eyeHeightMeters;
    constexpr std::size_t movementStepsPerWake = 64;
    std::uint64_t terrainRevision = 0;
    for (;;) {
        requested_.acquire();
        if (stop.stop_requested()) {
            return;
        }
        auto& step = *step_;
        if (terrainRevision != step.terrain->revision) {
            collision_.invalidateTerrain();
            terrainRevision = step.terrain->revision;
        }
        try {
            step.progress =
                wakeSurfaceMotion(step.motion.timeline, step.explorer, collision_, {step.target, movementStepsPerWake},
                                  radiusMeters, simulation::gravity::standardGravityMetersPerSecondSquared,
                                  maximumAltitudeMeters, step.terrain.get(), step.boundary);
        } catch (const std::exception& failure) {
            collision_.invalidateTerrain();
            std::fprintf(stderr, "[surface] Movement failed: %s\n", failure.what());
        }
        completed_.release();
    }
}

} // namespace derivean::application
