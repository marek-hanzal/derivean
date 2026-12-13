#pragma once

#include "world-magma/schema/MagmaAmount.hpp"

#include <cstdint>

namespace derivean::simulation::planet {

// Placement accounts. Later thermal exchange is part of the upper silicate stock.
struct LavaTotals {
    std::uint64_t pulseCount{};
    world::MagmaAmount delivered{};
    world::QuantityCount stationMass{};
    world::QuantityCount floorMass{};
    world::QuantityCount roofMass{};
    world::QuantityCount emittedEnergy{};
    world::QuantityCount conductedEnergy{};
};

} // namespace derivean::simulation::planet
