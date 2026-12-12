#pragma once

namespace derivean::simulation::interior {

struct HydrostaticState {
    double enclosedMassKilograms;
    double densityKilogramsPerCubicMeter;
    double temperatureKelvin;
};

} // namespace derivean::simulation::interior
