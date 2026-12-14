#pragma once
#include "matter/schema/ComponentMass.hpp"
#include "thermodynamics/schema/PhaseConstraints.hpp"
#include <span>

namespace derivean::simulation::hydrostatic {
struct MaterialRequest {
    // Actual shell kilograms and optional total energy in joules. Views live for one evaluation.
    std::span<const world::ComponentMass> components;
    double enclosedMassFraction;
    double pressurePascals;
    double temperatureKelvin;
    thermodynamics::PhaseConstraints constraints;
};
} // namespace derivean::simulation::hydrostatic
