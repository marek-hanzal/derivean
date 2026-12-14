#include "planet-motion-stage/fn/AdvanceMotionStage.hpp"
#include "planet-motion-stage/fn/StepResolution.hpp"
#include "planet-motion-step/fn/TrialMotion.hpp"
#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace derivean::simulation::motion {
std::expected<MotionStepTrial, MotionError> advanceMotionStage(const MotionStage& start, std::uint64_t revision,
                                                               double seconds, MaterialProvider material,
                                                               std::stop_token cancellation, MotionLimits limits) try {
    if (!start.matter || !start.matter->fields || !start.gravity.mechanics.field ||
        start.gravity.mechanics.field->fields != start.matter->fields ||
        start.mesh.nodes.size() != start.matter->fields->extents.size() || !material || !(seconds * 0.5 > 0) ||
        !std::isfinite(seconds) || !(limits.maximumSubstepSeconds > 0) || !std::isfinite(limits.maximumRelativeError) ||
        !(limits.maximumRelativeError > 0) || !limits.maximumSubsteps) {
        return std::unexpected(MotionError{"invalid initial motion stage, duration or limits"});
    }
    if (cancellation.stop_requested()) {
        return std::unexpected(MotionError{"motion cancelled"});
    }
    const auto [physicalLimit, point] = stableDuration(start);
    if (!(physicalLimit > 0)) {
        return std::unexpected(MotionError{"motion has no representable stable duration", point});
    }
    if (seconds > std::min(physicalLimit, limits.maximumSubstepSeconds)) {
        const double retry = std::min(0.95 * physicalLimit, limits.maximumSubstepSeconds);
        return std::unexpected(MotionError{"motion requires shorter physical intervals", point, 0, retry});
    }
    auto trial = trialMotion(start, revision, seconds, material, cancellation, limits.maximumRelativeError);
    if (cancellation.stop_requested()) {
        return std::unexpected(MotionError{"motion cancelled"});
    }
    return trial;
} catch (const std::bad_alloc&) {
    return std::unexpected(MotionError{"motion step exhausted storage"});
} catch (const std::length_error&) {
    return std::unexpected(MotionError{"motion step storage capacity exceeded"});
}
} // namespace derivean::simulation::motion
