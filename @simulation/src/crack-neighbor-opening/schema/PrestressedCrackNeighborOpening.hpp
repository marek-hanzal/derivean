#pragma once

#include "crack-neighbor-opening/schema/CrackNeighborOpening.hpp"

namespace derivean::simulation::crackNeighborOpening {

struct PrestressedCrackNeighborOpening {
    CrackNeighborOpening opening;
    double placementForceNewtons;
    double axialForceBeforeNewtons;
    double axialForceAfterNewtons;
    double frameComplianceBeforeMetersPerNewton;
    double frameComplianceAfterMetersPerNewton;
    double peakTensionBeforePascals;
    double peakTensionIncreasePascals;
    double tensileLimitPascals;
};

} // namespace derivean::simulation::crackNeighborOpening
