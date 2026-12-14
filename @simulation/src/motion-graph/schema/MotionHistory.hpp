#pragma once
#include "planet-motion/schema/MotionReport.hpp"
#include "sample-time/schema/ExactSeconds.hpp"

namespace derivean::simulation::motion {
// Only accepted private intervals contribute. No previous trial or published run is replayed.
struct MotionHistory {
    time::ExactSeconds coveredSeconds{};
    MotionReport report{};
    std::vector<MotionWork> roundoff{};
};
} // namespace derivean::simulation::motion
