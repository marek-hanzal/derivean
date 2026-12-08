#pragma once

namespace derivean::simulation::mixtureCooling {

struct MixtureEquilibrium {
    double temperatureKelvin;
    double isothermalMeltFraction;
    double temperatureSlopeKelvinPerJoule = 0.0;
};

} // namespace derivean::simulation::mixtureCooling
