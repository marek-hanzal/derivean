#pragma once

#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-motion/schema/SurfaceMotionDraft.hpp"
#include "time/fn/SimulationClockOperations.hpp"
#include "time/schema/SimulationAdvance.hpp"

namespace derivean::engine::surfaceExplorer {

[[nodiscard]] inline SurfaceMotionDraft beginSurfaceMotion(const SurfaceMotionTimeline& motion) {
    return {motion, motion.inputs.size()};
}

inline void commitSurfaceMotion(SurfaceMotionTimeline& motion, const SurfaceMotionDraft& draft) noexcept {
    motion.confirmed = draft.timeline.confirmed;
    motion.held = draft.timeline.held;
    const auto consumed = draft.admittedInputCount - draft.timeline.inputs.size();
    for (std::size_t index = 0; index < consumed; ++index) {
        motion.inputs.pop_front();
    }
    // A transition can arrive after dispatch with an older SDL timestamp.
    // Preserve queue order and start it at the first unsealed instant.
    for (auto& command : motion.inputs) {
        if (simulation::time::compareSimulationClocks(command.clock, motion.confirmed) >= 0) {
            break;
        }
        command.clock = motion.confirmed;
    }
}

[[nodiscard]] inline bool drivesSurfaceMotion(const SurfaceMotion& held, bool flying) noexcept {
    return held.forward != 0.0 || held.lateral != 0.0 || (flying && held.vertical != 0.0);
}

enum class MotionBoundary { Observation, TickEndpoint };

[[nodiscard]] bool queueSurfaceMotion(SurfaceMotionTimeline& timeline, const TimedSurfaceMotion& input);

[[nodiscard]] simulation::time::SimulationProgress wakeSurfaceMotion(
    SurfaceMotionTimeline& timeline, SurfaceExplorer& explorer, SurfacePlayerCollision& collision,
    simulation::time::SimulationAdvance request, double radiusMeters, double gravityMetersPerSecondSquared,
    double maximumAltitudeMeters, const SurfaceRelief* relief = nullptr,
    MotionBoundary boundary = MotionBoundary::Observation);

} // namespace derivean::engine::surfaceExplorer
