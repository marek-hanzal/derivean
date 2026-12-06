#pragma once

#include <cstdint>

namespace derivean::simulation::material {

enum class MaterialIdentifier : std::uint8_t {
    Void = 0,
    SilicateMagma = 1,
};

} // namespace derivean::simulation::material
