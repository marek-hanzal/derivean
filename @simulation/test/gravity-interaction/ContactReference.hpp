#pragma once
#include "gravity-interaction/schema/GravityInteraction.hpp"

namespace derivean::simulation::test::gravityInteraction {
// Two wedges with the same base vectors (1,0) and (skew,side), extending away from the gap.
struct ContactGeometry {
    double lowerHeight;
    double upperHeight;
    double shift;
    double skew;
    double side;
    double gap;
    double bevelSlope{};
};

gravity::GravityInteraction contactReference(const ContactGeometry& geometry, int order);
} // namespace derivean::simulation::test::gravityInteraction
