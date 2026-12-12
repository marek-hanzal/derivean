#pragma once

#include <cstddef>

namespace derivean::simulation::magma {

struct MantleCell {
    std::size_t firstPortion;
    std::size_t portionCount;
    double temperatureKelvin;
    double densityAnomalyKilogramsPerCubicMeter;
    double buoyancyMetersPerSecondSquared;
    double impactHeatingJoules = 0.0;                 // Deposited here at assembly, independent of later transport.
    double innerFaceExchangeKilogramsPerSecond = 0.0; // Each direction.
    double innerFaceConvectiveFluxWattsPerSquareMeter = 0.0; // Positive outward.
    double dynamicPressurePascals = 0.0;
    double innerFaceOutwardKilogramsPerSecond = 0.0; // Positive from below.
};

} // namespace derivean::simulation::magma
