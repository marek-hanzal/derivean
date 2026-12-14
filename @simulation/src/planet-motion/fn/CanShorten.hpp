#pragma once
#include "planet-motion/schema/MotionError.hpp"

namespace derivean::simulation::motion {
[[nodiscard]] inline bool canShorten(const MotionError& error) {
    return error.retrySeconds.has_value() || error.materialLimit || error.shorterStepMayHelp;
}
} // namespace derivean::simulation::motion
