#pragma once

namespace derivean::simulation::granularPile {

struct GranularPileReadings {
    double leftHeightMeters;
    double centerHeightMeters;
    double rightHeightMeters;
    double leftOutwardSlopeRadians;
    double rightOutwardSlopeRadians;
    double totalMassKilograms;
    double gravitationalEnergyJoules;
};

} // namespace derivean::simulation::granularPile
