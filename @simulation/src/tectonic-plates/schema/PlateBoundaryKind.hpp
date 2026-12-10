#pragma once

#include <cstdint>

namespace derivean::simulation::tectonicPlates {

enum class PlateBoundaryKind : std::uint8_t {
    Interior = 0U,
    Divergent = 1U,
    Convergent = 2U,
    Transform = 3U,
    Stationary = 4U,
};

} // namespace derivean::simulation::tectonicPlates
