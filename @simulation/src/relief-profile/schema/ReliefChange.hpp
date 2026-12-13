#pragma once

#include "world-balance/schema/MaterialBalance.hpp"

namespace derivean::simulation::planet {

struct ReliefChange {
    double durationSeconds{};
    double openingSurfaceHeightMeters{};
    double openingBasalDisplacementMeters{};
    double openingPressureAnomalyPascals{};
    double surfaceMassGainKilograms{};
    double basalMassGainKilograms{};
    // Attribute the simultaneous change to upper stock at the opening base, then movement of that base.
    double surfaceHeightGainMeters{};
    double compensationHeightGainMeters{};
    world::QuantityCount surfaceMassGainCounts{};
    world::QuantityCount basalMassGainCounts{};
};

} // namespace derivean::simulation::planet
