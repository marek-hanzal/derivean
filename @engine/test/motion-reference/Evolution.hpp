#pragma once
#include "Prediction.hpp"
#include "planet-motion/schema/MotionResult.hpp"

namespace derivean::engine::test::motionReference {
using simulation::motion::MotionResult;
inline constexpr double intervalSeconds = 1;

inline Vector3Double velocity(const MotionResult& result, std::size_t point) {
    const auto& fields = *result.matter->fields;
    return scaleVector(fields.momentumKilogramMetersPerSecond.at(point), 1 / massKilograms(fields, point));
}

void compareSubsteps(const world::MatterView& start, double initialPotential, const MotionResult& coarse,
                     const MotionResult& fine);

[[nodiscard]] MotionResult measureInterval(const world::MatterView& initial, double initialPotential,
                                           double startSeconds, double durationSeconds, double maximumSeconds);
void describeFirstStep(const Prediction& prediction, const MotionResult& result);
void measureGravityCost(const Prediction& prediction, const MotionResult& first, const MotionResult& second);
void checkEvolution(std::span<const Prediction> predictions);
} // namespace derivean::engine::test::motionReference
