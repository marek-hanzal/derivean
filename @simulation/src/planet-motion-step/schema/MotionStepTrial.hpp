#pragma once
#include "planet-motion-stage/schema/MotionStage.hpp"
#include "planet-motion/schema/MotionBalance.hpp"
#include "planet-motion/schema/MotionWork.hpp"

namespace derivean::simulation::motion {
struct MotionStepTrial {
    MotionStage end;
    MotionBalance balance;
    std::vector<MotionWork> work;
    double relativeError;
};
} // namespace derivean::simulation::motion
