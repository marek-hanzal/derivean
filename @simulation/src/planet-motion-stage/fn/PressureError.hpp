#pragma once
#include "planet-motion-stage/schema/MotionStage.hpp"
#include "planet-motion/schema/MotionError.hpp"
#include <cstddef>
#include <expected>

namespace derivean::simulation::motion {
[[nodiscard]] std::expected<double, MotionError> pressureError(const MotionStage& start, const MotionStage& middle,
                                                               const MotionStage& end, std::size_t point,
                                                               double seconds, double spatialRate, double work,
                                                               double maximumRelativeError);
} // namespace derivean::simulation::motion
