#pragma once
#include "world-vector/schema/Vector3Double.hpp"

namespace derivean::simulation::gravity::slender {
// Integrated over physical separation area, before applying the common scale in newtons.
struct FilamentIntegral {
    double potentialMeters;
    world::Vector3Double forceIntegral;
    world::Vector3Double firstMomentMeters;
    world::Vector3Double secondMomentMeters;
};
} // namespace derivean::simulation::gravity::slender
