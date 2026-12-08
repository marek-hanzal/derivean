#pragma once

#include "world/type/SimulationWorldState.hpp"

namespace derivean::engine::player {

// Minimum feet elevation [m] (above reference sphere planetRadiusMeters) strictly above all possible planetary
// terrain relief + local floor/cliff clearance, above which leaving verified collision patch coverage is provably safe (#120).
float computeSafeUnprobedFlightFeetElevationMeters(
    const world::SimulationWorldState& worldState,
    float localGroundElevationMeters
) noexcept;

} // namespace derivean::engine::player
