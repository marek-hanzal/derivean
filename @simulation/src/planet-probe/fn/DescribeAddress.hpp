#pragma once

#include "world-volume/schema/VolumeAddress.hpp"

#include <nlohmann/json.hpp>

namespace derivean::simulation::planet {

[[nodiscard]] inline nlohmann::json describeAddress(const world::VolumeAddress& address) {
    return {{"block", address.block},
            {"root", address.root},
            {"offset", address.offset},
            {"horizontalLevel", address.horizontalLevel},
            {"depthLevel", address.depthLevel}};
}

} // namespace derivean::simulation::planet
