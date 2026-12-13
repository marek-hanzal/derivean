#pragma once
#include "world-vector/schema/Vector3Double.hpp"

namespace derivean::world {
struct SectionPlane {
    Vector3Double originMeters;
    Vector3Double horizontalSpanMeters;
    Vector3Double verticalSpanMeters;
    // If the plane lies on a shared face, choose the side of horizontal cross vertical, or its opposite.
    bool positiveNormalSide = true;
};
} // namespace derivean::world
