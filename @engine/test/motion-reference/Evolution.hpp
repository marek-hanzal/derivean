#pragma once
#include "Prediction.hpp"
#include "planet-motion/schema/MotionResult.hpp"

namespace derivean::engine::test::motionReference {
using simulation::motion::MotionResult;
inline constexpr double intervalSeconds = 1;

[[nodiscard]] MotionResult measureInterval(const world::MatterView& initial, double initialPotential,
                                           double startSeconds, double durationSeconds, double maximumSeconds);
void describeFirstStep(const Prediction& prediction, const MotionResult& result);
void measureGravityCost(const Prediction& prediction, const MotionResult& first, const MotionResult& second);
void checkEvolution(std::span<const Prediction> predictions);
} // namespace derivean::engine::test::motionReference
