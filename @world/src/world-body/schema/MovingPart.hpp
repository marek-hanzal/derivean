#pragma once
#include "world-balance/schema/AngularMomentum.hpp"
#include "world-frame/schema/Quaternion.hpp"
#include "world-layout/schema/MaterialLayout.hpp"
#include "world-material/schema/MaterialContribution.hpp"

namespace derivean::world {

// The orientation supplies layout.axes. The origin need not be the centre of mass.
// Only listed patches move together. All gaps belong to the surrounding world.
struct MovingPart {
    std::vector<MaterialContribution> portions;
    MaterialLayout layout;
    Quaternion orientation;
    AngularMomentum angularMomentum{};
    // Derived reverse index for replacing only this part's spatial references.
    std::vector<VolumeAddress> indexedRoots{};
};

} // namespace derivean::world
