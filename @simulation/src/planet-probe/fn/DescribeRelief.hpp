#pragma once

#include "relief-profile/schema/ReliefProfile.hpp"
#include "world-balance/constant/Resolution.hpp"
#include "world-balance/fn/Encoding.hpp"

#include <nlohmann/json.hpp>

namespace derivean::simulation::planet {

[[nodiscard]] inline nlohmann::json describeRelief(const ReliefProfile& profile) {
    nlohmann::json result{{"surfaceHeightMeters", profile.surfaceHeightMeters},
                          {"basalDisplacementMeters", profile.basalDisplacementMeters},
                          {"thicknessMeters", profile.thicknessMeters},
                          {"surfaceDensityKilogramsPerCubicMeter", profile.surfaceDensityKilogramsPerCubicMeter},
                          {"basalDensityKilogramsPerCubicMeter", profile.basalDensityKilogramsPerCubicMeter},
                          {"compensationRadiusMeters", profile.compensationRadiusMeters},
                          {"pressureAnomalyPascals", profile.pressureAnomalyPascals},
                          {"uncompensatedHeightMeters", profile.uncompensatedHeightMeters}};
    if (profile.change) {
        const auto& change = *profile.change;
        result["change"] = {{"durationSeconds", change.durationSeconds},
                            {"openingSurfaceHeightMeters", change.openingSurfaceHeightMeters},
                            {"openingBasalDisplacementMeters", change.openingBasalDisplacementMeters},
                            {"openingPressureAnomalyPascals", change.openingPressureAnomalyPascals},
                            {"openingDynamicSupportMeters", change.openingDynamicSupportMeters},
                            {"openingUpperSupportMeters", change.openingUpperSupportMeters},
                            {"sheetMassGainCounts", world::encodeCount(change.sheetMassGainCounts)},
                            {"magmaMassGainCounts", world::encodeCount(change.magmaMassGainCounts)},
                            {"magmaMassGainKilograms", change.magmaMassGainKilograms},
                            {"upperAdjustmentMassGainCounts", world::encodeCount(change.upperAdjustmentMassGainCounts)},
                            {"compensationMassGainCounts", world::encodeCount(change.compensationMassGainCounts)},
                            {"sheetHeightGainMeters", change.sheetHeightGainMeters},
                            {"upperAdjustmentHeightGainMeters", change.upperAdjustmentHeightGainMeters},
                            {"basalHeightGainMeters", change.basalHeightGainMeters},
                            {"surfaceMassGainKilograms", change.surfaceMassGainKilograms},
                            {"basalMassGainKilograms", change.basalMassGainKilograms},
                            {"surfaceHeightGainMeters", change.surfaceHeightGainMeters},
                            {"compensationHeightGainMeters", change.compensationHeightGainMeters},
                            {"magmaHeightGainMeters", change.magmaHeightGainMeters},
                            {"massFractionBits", world::massFractionBits},
                            {"surfaceMassGainCounts", world::encodeCount(change.surfaceMassGainCounts)},
                            {"basalMassGainCounts", world::encodeCount(change.basalMassGainCounts)}};
    }
    return result;
}

} // namespace derivean::simulation::planet
