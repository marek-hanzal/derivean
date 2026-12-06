#pragma once

#include <cstdint>

namespace derivean::simulation::material {

enum class MaterialPhase : std::uint8_t {
    Gas = 0U,
    Solid = 1U,
    Granular = 2U,
    Liquid = 3U,
};

} // namespace derivean::simulation::material
