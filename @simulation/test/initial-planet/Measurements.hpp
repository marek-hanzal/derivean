#pragma once
#include "hydrostatic/schema/RadialSolution.hpp"
#include "initial-planet/schema/Parameters.hpp"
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

Measurements inspectShells(int& failures, const std::string& inputs, const initialPlanet::Parameters& parameters,
                           double referenceEntropy, const hydrostatic::RadialSolution& solution);
} // namespace derivean::simulation::test::initialControls
