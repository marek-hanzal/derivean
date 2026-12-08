#pragma once

namespace derivean::simulation::granularPile {

struct GranularPileState {
    double leftMassKilograms;
    double centerMassKilograms;
    double rightMassKilograms;
    double dissipatedEnergyJoules = 0.0;
};

} // namespace derivean::simulation::granularPile
