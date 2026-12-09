#pragma once

#include "radiative-cooling/schema/ThermalReservoir.hpp"

namespace derivean::simulation::thermalSphere {

struct SphericalThermalReservoir {
    double massKilograms;
    double radiatingAreaSquareMeters;
    radiativeCooling::ThermalReservoir surfaceEnergyBudget;
};

} // namespace derivean::simulation::thermalSphere
