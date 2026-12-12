#pragma once

#include "magma/schema/MeltingInterval.hpp"

namespace derivean::simulation::convection {

struct ExchangeFace {
    magma::MeltingInterval interval;
    double pressurePascals;
    double temperatureKelvin;
    double temperatureResponse;
    double densityKilogramsPerCubicMeter;
    double accelerationPerKelvinPerMeter;
    double lengthMeters;
    double separationMeters;
};

} // namespace derivean::simulation::convection
