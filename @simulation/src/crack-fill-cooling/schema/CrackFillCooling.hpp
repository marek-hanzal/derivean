#pragma once

#include <vector>

namespace derivean::simulation::crackFillCooling {

struct CrackFillCooling {
    double feedRemainingKilograms = 0.0;
    double solidMassKilograms = 0.0;
    double liquidMassKilograms = 0.0;
    double fillEnthalpyJoules = 0.0;
    double heatToWallsJoules = 0.0;
    double lastFreezeSeconds = 0.0;
    std::vector<double> bondedAreasSquareMeters;
};

} // namespace derivean::simulation::crackFillCooling
