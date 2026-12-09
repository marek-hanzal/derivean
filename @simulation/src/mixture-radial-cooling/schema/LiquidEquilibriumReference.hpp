#pragma once

namespace derivean::simulation::mixtureRadialCooling {

struct LiquidEquilibriumReference {
    double temperatureKelvin = 0.0;
    double enthalpyJoulesPerSquareMeter = 0.0;
    double heatCapacityJoulesPerSquareMeterKelvin = 0.0;
};

} // namespace derivean::simulation::mixtureRadialCooling
