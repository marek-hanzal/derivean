#pragma once

#include <cstdint>

namespace derivean::simulation::material {

enum class MaterialOrigin : std::uint8_t {
    Void = 0U,
    Igneous = 1U,
    Metamorphic = 2U,
    Sedimentary = 3U,
    Unconsolidated = 4U,
    Fluid = 5U,
    Organic = 6U,
};

} // namespace derivean::simulation::material
