#pragma once

namespace derivean::simulation::hydrostatic {
struct TransitionSample {
    double pressurePascals;
    double temperatureKelvin;
    double slopePascalsPerKelvin;
    bool changesLiquidFraction;
};
} // namespace derivean::simulation::hydrostatic
