#pragma once

#include "world-balance/schema/PortionAddress.hpp"
#include "world-material/schema/MaterialState.hpp"
#include <optional>
#include <vector>

namespace derivean::world {

struct MaterialRegion {
    MaterialState state = MaterialState::Unavailable;
    std::vector<PortionAddress> owners;
    std::optional<PortionAddress> poreHost;
    std::optional<VolumeAddress> unlocatedStock;
    auto operator<=>(const MaterialRegion&) const = default;
};

} // namespace derivean::world
