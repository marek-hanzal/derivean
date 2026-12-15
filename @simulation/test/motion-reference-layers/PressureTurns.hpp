#pragma once
#include "planet-motion-stage/fn/StepResolution.hpp"

namespace derivean::simulation::test::motionReference::layers {
motion::MotionStage prescribedStage(world::Vector3Double origin, double neighborLength = 0);
motion::MotionStage prescribedVolume(const world::MaterialVolume& volume);
std::expected<motion::LocatedValue, motion::MotionError> estimateDrift(const motion::MotionStage& start,
                                                                       motion::MotionStage& end, double seconds,
                                                                       std::span<motion::MotionWork> work);
void checkPressureTurns();
} // namespace derivean::simulation::test::motionReference::layers
