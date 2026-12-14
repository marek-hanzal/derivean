#pragma once
#include "thermodynamics/schema/ComponentPhases.hpp"
#include "thermodynamics/schema/EvaluationPurpose.hpp"
#include <vector>

namespace derivean::simulation::thermodynamics {
struct ThermodynamicState {
    EvaluationPurpose purpose;
    double pressurePascals;
    double temperatureKelvin;
    double densityKilogramsPerCubicMeter;
    double volumeCubicMeters;
    double internalEnergyJoules;
    double specificEntropyJoulesPerKilogramKelvin;
    std::vector<ComponentPhases> components;
};
} // namespace derivean::simulation::thermodynamics
