#pragma once
#include "matter/schema/ComponentMass.hpp"
#include "thermodynamics/schema/PhaseConstraints.hpp"
#include <optional>
#include <span>

namespace derivean::simulation::hydrostatic {
struct MaterialRequest {
    // Actual shell kilograms and optional total energy in joules. Views live for one evaluation.
    std::span<const world::ComponentMass> components;
    double enclosedMassFraction;
    double pressurePascals;
    double temperatureKelvin;
    thermodynamics::PhaseConstraints constraints;
    // At fixed entropy the material law solves for the temperature at this pressure.
    std::optional<double> specificEntropyJoulesPerKilogramKelvin{};
};
} // namespace derivean::simulation::hydrostatic
