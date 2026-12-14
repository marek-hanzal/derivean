#pragma once
#include "planet-motion-step/schema/MotionStepTrial.hpp"
#include "sample-time/schema/PhysicalInterval.hpp"
#include <memory>

namespace derivean::simulation::motion {
struct MotionTrial {
    std::shared_ptr<const MotionStage> source;
    time::PhysicalInterval physical;
    // A cut carries only the evaluated start of this interval.
    std::shared_ptr<const MotionStepTrial> step;
    bool materialLimit = false;
};
} // namespace derivean::simulation::motion
