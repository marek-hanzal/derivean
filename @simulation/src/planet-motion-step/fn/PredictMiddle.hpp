#pragma once
#include "planet-motion-stage/fn/EvaluateStage.hpp"

namespace derivean::simulation::motion {
[[nodiscard]] std::expected<std::vector<world::MaterialVolume>, MotionError> predictorVolumes(
    const MotionStage& start, double halfDurationSeconds, std::stop_token cancellation);

[[nodiscard]] std::expected<MotionStage, MotionError> predictMiddle(const MotionStage& start, std::uint64_t revision,
                                                                    double durationSeconds,
                                                                    std::span<const world::MaterialVolume> volumes,
                                                                    MaterialProvider material,
                                                                    std::stop_token cancellation);
} // namespace derivean::simulation::motion
