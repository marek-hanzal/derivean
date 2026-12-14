#pragma once
#include "planet-motion-stage/fn/EvaluateStage.hpp"

namespace derivean::simulation::motion {
[[nodiscard]] std::expected<std::optional<MotionStage>, MotionError> predictMiddle(
    const MotionStage& start, std::uint64_t revision, std::span<const world::MaterialVolume> volumes,
    MaterialProvider material, std::stop_token cancellation);
} // namespace derivean::simulation::motion
