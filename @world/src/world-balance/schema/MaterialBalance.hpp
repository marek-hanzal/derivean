#pragma once

#include <array>

namespace derivean::world {

using QuantityCount = __int128;
using UnsignedCount = unsigned __int128;
static_assert(sizeof(QuantityCount) == 16);

// Signed local units. Only projections to physical laws and displays round to binary64.
struct MaterialBalance {
    QuantityCount mass{};
    // The accounting version pins one common energy reference across every material and owner.
    QuantityCount internalEnergy{};
    std::array<QuantityCount, 3> momentum{};
    bool operator==(const MaterialBalance&) const = default;
};

} // namespace derivean::world
