#pragma once

#include "world-balance/schema/MaterialBalance.hpp"

#include <array>

namespace derivean::simulation::planet {

struct ReliefTransfers {
    std::array<world::QuantityCount, 4> outwardSurfaceMassCounts{};
    std::array<world::QuantityCount, 4> outwardBasalMassCounts{};
    std::array<world::QuantityCount, 4> outwardSheetMassCounts{};
    world::QuantityCount sheetMassGainCounts{};
    world::QuantityCount surfaceMassGainCounts{};
    world::QuantityCount basalMassGainCounts{};
};

} // namespace derivean::simulation::planet
