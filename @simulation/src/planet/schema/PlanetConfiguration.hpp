#pragma once

#include "world-grid/constant/Resolution.hpp"

#include <cstdint>

namespace derivean::simulation::planet {

struct PlanetConfiguration {
    std::uint64_t seed = 42U;
    std::uint32_t panelWidth = world::detailedPanelWidth;
};

} // namespace derivean::simulation::planet
