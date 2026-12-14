#pragma once
#include "planet-motion/fn/RecoverMotionMaterial.hpp"

namespace derivean::simulation::test::motionReference {
inline constexpr double heatCapacityRatio = 5.0 / 3;

std::expected<motion::MotionMaterial, motion::MotionError> recoverReferenceGas(const world::MaterialFields& fields,
                                                                               std::stop_token cancellation);
} // namespace derivean::simulation::test::motionReference
