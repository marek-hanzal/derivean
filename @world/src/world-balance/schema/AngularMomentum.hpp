#pragma once
#include "world-balance/schema/MaterialBalance.hpp"

namespace derivean::world {

// Intrinsic angular momentum about a part's centre of mass, in planet axes.
// One count is one linear momentum quantum acting at one metre.
struct AngularMomentum {
    std::array<QuantityCount, 3> counts{};
    bool operator==(const AngularMomentum&) const = default;
};

} // namespace derivean::world
