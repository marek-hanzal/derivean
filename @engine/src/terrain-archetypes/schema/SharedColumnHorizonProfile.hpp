#pragma once

#include "terrain-archetypes/constant/GeologicalVolumeStackConstants.hpp"
#include "terrain-archetypes/schema/PreparedGeologicalHorizon.hpp"

#include <array>
#include <cstdint>

namespace derivean::engine::terrainArchetypes {

// Deduplicated vertical stratigraphic horizon profile shared across all 3D columns inside a brick or tile that map
// to identical underlying crustal stratigraphy, keeping inner-loop horizon lookups resident in L1 cache.
struct SharedColumnHorizonProfile {
    std::array<PreparedGeologicalHorizon, maximumPreparedGeologicalHorizons> horizons{};
    std::uint8_t horizonCount = 0U;

    bool operator==(const SharedColumnHorizonProfile&) const = default;
};

} // namespace derivean::engine::terrainArchetypes
