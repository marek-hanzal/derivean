#pragma once
#include <compare>
#include <cstdint>

namespace derivean::world {

// Parts of one object can have independent frames. Neither index encodes a material or a bond.
struct PartIdentity {
    std::uint64_t body{};
    std::uint64_t part{};
    auto operator<=>(const PartIdentity&) const = default;
};

} // namespace derivean::world
