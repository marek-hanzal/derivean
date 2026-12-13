#pragma once
#include "world-balance/schema/MaterialBalance.hpp"

namespace derivean::world {
// A slice of the surrounding stock in normal distance from the cube centre.
// Opposite faces carry opposite momenta. Only their kinetic energy survives aggregation.
struct FacePulse {
    double innerMeters{};
    double outerMeters{};
    double soundSpeedMetersPerSecond{};
    double normalSpeedMetersPerSecond{};
    double pressureChangePascals{};
    QuantityCount kineticEnergy{};
};
} // namespace derivean::world
