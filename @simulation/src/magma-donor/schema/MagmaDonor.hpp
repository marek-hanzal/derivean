#pragma once

#include "world-magma/schema/MagmaAmount.hpp"

#include <cstddef>

namespace derivean::simulation::planet {

struct MagmaDonor {
    world::MagmaAmount retained{};
    // Supply from below limits extraction but does not replenish the opening stock.
    world::QuantityCount upwellingMass{};
    std::size_t faceIndex{};
    std::size_t sourceIndex{};
    std::size_t targetIndex{};
};

} // namespace derivean::simulation::planet
