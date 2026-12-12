#pragma once
#include "world-balance/schema/PortionAddress.hpp"

namespace derivean::world {

struct PartPatchAddress {
    PartIdentity part{};
    std::size_t patch{};
    auto operator<=>(const PartPatchAddress&) const = default;
};

} // namespace derivean::world
