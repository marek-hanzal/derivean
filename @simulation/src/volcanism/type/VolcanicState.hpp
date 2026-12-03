#pragma once

#include "volcanism/type/VolcanicFeed.hpp"
#include "volcanism/type/VolcanicTerrain.hpp"

#include <vector>

namespace derivean::volcanism {

// Persistent volcanic vents and per-cell extrusive magma feed for the committed step.
struct VolcanicState {
    std::vector<VolcanicVent> vents;
    std::vector<VolcanicFeed> feed; // per-cell rates, empty when no fresh surface magma was supplied
};

} // namespace derivean::volcanism
