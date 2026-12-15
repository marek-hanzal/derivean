#include "planet-motion/fn/EvaluateMotion.hpp"
#include "planet-motion-stage/fn/EvaluateStage.hpp"
#include <stdexcept>

namespace derivean::simulation::motion {
std::expected<MotionResult, MotionError> evaluateMotion(const world::MatterView& matter, MaterialProvider material,
                                                        std::stop_token cancellation,
                                                        const GravityBatch& gravityBatch) try {
    auto stage = evaluateStage(matter, material, cancellation, gravityBatch);
    if (!stage) {
        return std::unexpected(std::move(stage.error()));
    }
    MotionReport report;
    report.acceleration = std::move(stage->forces.averages);
    return MotionResult{std::move(stage->matter), std::move(stage->material.states),
                        std::move(stage->gravity.mechanics), std::move(report)};
} catch (const std::bad_alloc&) {
    return std::unexpected(MotionError{"motion exhausted storage"});
} catch (const std::length_error&) {
    return std::unexpected(MotionError{"motion storage capacity exceeded"});
}
} // namespace derivean::simulation::motion
