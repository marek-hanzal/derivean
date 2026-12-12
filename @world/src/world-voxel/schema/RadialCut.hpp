#pragma once

#include "world-vector/schema/Vector3Double.hpp"

#include <optional>

namespace derivean::world::intersection {

// Outside the cap s = a + b*s/r. A zero cut uses an untruncated field anchored at the cube centre.
struct RadialCut {
    Vector3Double center;
    double centerRadiusMeters;
    double centerScaleMeters;
    double planeMeters;
    double sphereMeters;
    int outwardAxis;
    double squaredRadiusResidual{};
    double halfCurvatureBound{};
    std::optional<double> transportedConstant{}; // |center|² − R² before rotating the material.
};

} // namespace derivean::world::intersection
