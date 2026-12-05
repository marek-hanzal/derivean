#pragma once

#include "magmatism/type/VolcanicFeed.hpp"
#include "volcanism/type/VolcanicTerrain.hpp"

#include <vector>

namespace derivean::volcanism {

// Persistent volcanic vents and per-cell extrusive magma feed for the committed step.
struct VolcanicState {
    std::vector<VolcanicVent> vents;
    std::vector<magmatism::VolcanicFeed> feed; // per-cell rates, empty when no fresh surface magma was supplied
    bool operator==(const VolcanicState&) const = default;
};

} // namespace derivean::volcanism
