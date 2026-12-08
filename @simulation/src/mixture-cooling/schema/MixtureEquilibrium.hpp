#pragma once

#include <cstddef>

namespace derivean::simulation::mixtureCooling {

struct MixtureEquilibrium {
    double temperatureKelvin;
    double isothermalMeltFraction;
    double temperatureSlopeKelvinPerJoule = 0.0;
    // Search hint for the same table. The highest value denotes the fully liquid interval.
    std::size_t upperEnthalpyKnotIndex = 0;
};

} // namespace derivean::simulation::mixtureCooling
