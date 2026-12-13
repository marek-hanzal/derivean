#pragma once

#include "world-balance/schema/MaterialBalance.hpp"

namespace derivean::simulation::planet {

struct ReliefChange {
    double durationSeconds{};
    double openingSurfaceHeightMeters{};
    double openingBasalDisplacementMeters{};
    double openingPressureAnomalyPascals{};
    double openingDynamicSupportMeters{};
    double openingUpperSupportMeters{};
    double surfaceMassGainKilograms{};
    double basalMassGainKilograms{};
    double magmaMassGainKilograms{};
    // Attribute the simultaneous change to upper stock at the opening base, then movement of that base.
    double surfaceHeightGainMeters{};
    double basalHeightGainMeters{};
    // A second, additive breakdown by cause, in the order below.
    double sheetHeightGainMeters{};
    double upperAdjustmentHeightGainMeters{};
    double compensationHeightGainMeters{};
    double magmaHeightGainMeters{};
    world::QuantityCount upperAdjustmentMassGainCounts{};
    world::QuantityCount compensationMassGainCounts{};
    // Each contributes to the upper gain and is already subtracted from the lower gain.
    world::QuantityCount sheetMassGainCounts{};
    world::QuantityCount magmaMassGainCounts{};
    world::QuantityCount surfaceMassGainCounts{};
    world::QuantityCount basalMassGainCounts{};
};

} // namespace derivean::simulation::planet
