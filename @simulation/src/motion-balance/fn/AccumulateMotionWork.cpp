#include "motion-balance/fn/AccumulateMotionWork.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include <cmath>

namespace derivean::simulation::motion::detail {
namespace {
bool add(double& sum, double& remainder, double term, bool last) {
    world::CompensatedSum accumulated{sum, remainder};
    world::accumulate(accumulated, term);
    sum = last ? world::combined(accumulated) : accumulated.sum;
    remainder = accumulated.remainder;
    return std::isfinite(sum) && std::isfinite(remainder);
}

bool add(world::Vector3Double& sum, world::Vector3Double& remainder, world::Vector3Double term, bool last) {
    return add(sum.coordinateX, remainder.coordinateX, term.coordinateX, last) &&
           add(sum.coordinateY, remainder.coordinateY, term.coordinateY, last) &&
           add(sum.coordinateZ, remainder.coordinateZ, term.coordinateZ, last);
}
} // namespace

bool accumulateMotionWork(MotionWork& sum, MotionWork& remainder, const MotionWork& work, bool last) {
    return add(sum.pressureWorkJoules, remainder.pressureWorkJoules, work.pressureWorkJoules, last) &&
           add(sum.gravityWorkJoules, remainder.gravityWorkJoules, work.gravityWorkJoules, last) &&
           add(sum.pressureImpulseKilogramMetersPerSecond, remainder.pressureImpulseKilogramMetersPerSecond,
               work.pressureImpulseKilogramMetersPerSecond, last) &&
           add(sum.gravityImpulseKilogramMetersPerSecond, remainder.gravityImpulseKilogramMetersPerSecond,
               work.gravityImpulseKilogramMetersPerSecond, last) &&
           add(sum.gravityLoadImpulseKilogramMetersPerSecond, remainder.gravityLoadImpulseKilogramMetersPerSecond,
               work.gravityLoadImpulseKilogramMetersPerSecond, last);
}
} // namespace derivean::simulation::motion::detail
