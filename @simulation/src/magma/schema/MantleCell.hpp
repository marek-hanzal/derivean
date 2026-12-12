#pragma once

#include <cstddef>

namespace derivean::simulation::magma {

struct MantleCell {
    std::size_t firstPortion;
    std::size_t portionCount;
    double temperatureKelvin;
    double densityAnomalyKilogramsPerCubicMeter;
    double buoyancyMetersPerSecondSquared;
    double impactHeatingJoules = 0.0; // Deposited here at assembly, independent of later transport.
};

} // namespace derivean::simulation::magma
