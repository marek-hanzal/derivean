#pragma once

namespace derivean::simulation::material {

// Volume fractions a rock breaks into during mechanical and chemical weathering (sum to 1.0).
struct WeatheringProducts {
    double blockFraction = 0.0;
    double gravelFraction = 0.0;
    double sandFraction = 0.0;
    double siltFraction = 0.0;
    double clayFraction = 0.0;
    double soluteFraction = 0.0;
};

} // namespace derivean::simulation::material
