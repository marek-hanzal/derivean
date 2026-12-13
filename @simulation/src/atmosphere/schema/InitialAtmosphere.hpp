#pragma once

#include "atmosphere/schema/AtmosphereColumn.hpp"
#include "chemistry/schema/ElementMasses.hpp"

#include <vector>

namespace derivean::simulation::atmosphere {

struct InitialAtmosphere {
    chemistry::ElementMasses elements{};
    std::array<double, gasCount> partialPressuresPascals{};
    double vaporPressurePascals{};
    double surfacePressurePascals = 0.0;
    double meanMolarMassKilogramsPerMole = 0.0;
    // Conditions of the inherited chemical partition. No live surface temperature.
    double equilibrationTemperatureKelvin = 0.0;
    double oxygenFugacityOffsetLog10 = 0.0;
    std::vector<AtmosphereColumn> columns; // One vertically integrated gas inventory per polygon.
};

} // namespace derivean::simulation::atmosphere
