#pragma once

#include <cstddef>
#include <vector>

namespace derivean::simulation::thermalFractureOnset {

struct ThermalFractureOnset {
    double elapsedSeconds = 0.0;
    double heldPeakStressPascals = 0.0;
    double freePeakStressPascals = 0.0;
    double axialForceNewtonsPerMeter = 0.0;
    double restraintEnergyJoules = 0.0;
    std::vector<std::size_t> sectionsAtThreshold;
};

} // namespace derivean::simulation::thermalFractureOnset
