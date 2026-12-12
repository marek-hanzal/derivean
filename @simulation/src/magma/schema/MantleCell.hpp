#pragma once

#include <cstddef>

namespace derivean::simulation::magma {

struct MantleCell {
    std::size_t firstPortion;
    std::size_t portionCount;
    double temperatureKelvin;
    double densityAnomalyKilogramsPerCubicMeter;
    double buoyancyMetersPerSecondSquared;
};

} // namespace derivean::simulation::magma
