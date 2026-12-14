#pragma once
#include "planet-motion/schema/MotionWork.hpp"

namespace derivean::engine::planetDiagnostics {
// Sum the absolute values of the owner integrals before cancellation across owners.
struct PlanetWork {
    simulation::motion::MotionWork total;
    double absolutePressureWorkJoules;
    double absoluteGravityWorkJoules;
};
} // namespace derivean::engine::planetDiagnostics
