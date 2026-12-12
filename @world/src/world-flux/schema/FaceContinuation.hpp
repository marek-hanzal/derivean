#pragma once

#include "world-balance/schema/MaterialBalance.hpp"
#include "world-flux/schema/DirectedFace.hpp"
#include <map>

namespace derivean::world {

struct FaceContinuation {
    std::map<DirectedFace, MaterialBalance> remainders{};
    std::map<std::uint64_t, std::size_t> nextOutlet{};
    bool operator==(const FaceContinuation&) const = default;
};

} // namespace derivean::world
