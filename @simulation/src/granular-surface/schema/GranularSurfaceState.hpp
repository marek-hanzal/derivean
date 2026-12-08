#pragma once

#include <vector>

namespace derivean::simulation::granularSurface {

struct GranularSurfaceState {
    std::vector<double> cellMassKilograms;
    // Signed first-to-second transfers from the previous step carry the direction of sliding.
    std::vector<double> faceTransferKilograms;
    double dissipatedEnergyJoules = 0.0;
};

} // namespace derivean::simulation::granularSurface
