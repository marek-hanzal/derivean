#pragma once
#include "hydrostatic/schema/RadialSolution.hpp"
#include "initial-planet/schema/Parameters.hpp"
#include "thermodynamics/schema/ThermodynamicState.hpp"
#include <string>

namespace derivean::simulation::test::initialControls {
struct Measurements {
    double ironKilograms{};
    double silicateKilograms{};
    double liquidIronKilograms{};
    double liquidSilicateKilograms{};
    double volumeCubicMeters{};
    double internalEnergyJoules{};
    double maximumEntropyErrorJoulesPerKilogramKelvin{};
};

void reportSample(const std::string& inputs, double coordinate, const thermodynamics::ThermodynamicState& state,
                  double kilograms);

Measurements inspectShells(int& failures, const std::string& inputs, const initialPlanet::Parameters& parameters,
                           double referenceEntropy, const hydrostatic::RadialSolution& solution);
} // namespace derivean::simulation::test::initialControls
