#pragma once
#include "matter/schema/ComponentMass.hpp"
#include <vector>

namespace derivean::simulation::hydrostatic {
struct RadialShell {
    double innerMassFraction;
    double outerMassFraction;
    double innerRadiusMeters;
    double outerRadiusMeters;
    double innerPressurePascals;
    double outerPressurePascals;
    double volumeCubicMeters;
    std::vector<world::ComponentMass> components;
    double internalEnergyJoules;
    // Material evaluation point at half the shell mass.
    double pressurePascals;
    double temperatureKelvin;
};
} // namespace derivean::simulation::hydrostatic
