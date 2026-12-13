#pragma once
#include "world-vector/schema/Vector3Double.hpp"

namespace derivean::world {

// Both edges run from negative to positive strike in the section's containing frame.
struct FaultWall {
    Vector3Double topStartMeters;
    Vector3Double topEndMeters;
    Vector3Double bottomStartMeters;
    Vector3Double bottomEndMeters;
};

} // namespace derivean::world
