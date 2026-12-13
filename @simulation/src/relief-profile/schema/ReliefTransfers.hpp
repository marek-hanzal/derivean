#pragma once

#include "world-balance/schema/MaterialBalance.hpp"

#include <array>

namespace derivean::simulation::planet {

struct ReliefTransfers {
    std::array<world::QuantityCount, 4> outwardSurfaceMassCounts{};
    std::array<world::QuantityCount, 4> outwardBasalMassCounts{};
    world::QuantityCount surfaceMassGainCounts{};
    world::QuantityCount basalMassGainCounts{};
};

} // namespace derivean::simulation::planet
