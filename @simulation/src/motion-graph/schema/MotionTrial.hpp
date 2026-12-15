#pragma once
#include "planet-motion-step/schema/MotionStepTrial.hpp"
#include "planet-motion/schema/MotionError.hpp"
#include "sample-time/schema/PhysicalInterval.hpp"
#include <memory>
#include <optional>

namespace derivean::simulation::motion {
struct MotionTrial {
    std::shared_ptr<const MotionStage> source;
    time::PhysicalInterval physical;
    // Only a balanced step carries an endpoint. Failures retain the local diagnostic and any proposed offset.
    std::shared_ptr<const MotionStepTrial> step;
    std::optional<MotionError> failure{};
};
} // namespace derivean::simulation::motion
