#include "surface/fn/ComputeGreatCircleDistance.hpp"
#include <algorithm>
#include <cmath>

namespace derivean::render::simulation {

double computeGreatCircleDistanceMeters(
    const derivean::simulation::math::Vector3Double& firstDirection,
    const derivean::simulation::math::Vector3Double& secondDirection,
    double planetRadiusMeters
) noexcept {
    const double cosineAngle = std::clamp(
        derivean::simulation::math::computeDotProduct(firstDirection, secondDirection),
        -1.0,
        1.0
    );
    return std::acos(cosineAngle) * planetRadiusMeters;
}

} // namespace derivean::render::simulation
