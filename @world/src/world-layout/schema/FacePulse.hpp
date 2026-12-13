#pragma once
#include "world-balance/schema/MaterialBalance.hpp"
#include "world-contact/schema/CutPlane.hpp"
#include "world-cut/schema/CarriedCut.hpp"
#include <vector>

namespace derivean::world {
// A directed slab. All bounds are relative to the original face centreline
// origin, independent of subsequent dilation or replacement of its emitter.
struct FacePulse {
    double innerMeters{};
    double outerMeters{};
    double soundSpeedMetersPerSecond{};
    double normalSpeedMetersPerSecond{};
    double pressureChangePascals{};
    QuantityCount kineticEnergy{};
    std::array<QuantityCount, 3> momentum{};
    Vector3Double originMeters{};
    Vector3Double normal{};
    double reachMeters{};
    std::vector<CutPlane> planes{};
    std::vector<CarriedCut> cuts{};
};
} // namespace derivean::world
