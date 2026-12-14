#pragma once
#include "world-vector/schema/Vector3Double.hpp"

namespace derivean::engine::planetDiagnostics {
// Planetary XYZ, with angular momentum taken about the fixed origin (0, 0, 0) m.
struct HomogeneousMotion {
    double kineticEnergyJoules;
    world::Vector3Double angularMomentumKilogramMetersSquaredPerSecond;
};
} // namespace derivean::engine::planetDiagnostics
