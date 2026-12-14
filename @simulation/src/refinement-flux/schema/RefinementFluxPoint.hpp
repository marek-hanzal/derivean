#pragma once
#include "matter/schema/MaterialPointInput.hpp"
#include <cstdint>

namespace derivean::simulation::transfer {
struct RefinementFluxPoint {
    std::uint32_t point;
    world::MaterialPointInput material;
};
} // namespace derivean::simulation::transfer
