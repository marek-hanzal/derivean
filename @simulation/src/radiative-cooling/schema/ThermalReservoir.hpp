#pragma once

namespace derivean::simulation::radiativeCooling {

struct ThermalReservoir {
    double initialEnergyJoulesPerSquareMeter;
    double heatCapacityJoulesPerSquareMeterKelvin;
    double emissivity;
};

} // namespace derivean::simulation::radiativeCooling
