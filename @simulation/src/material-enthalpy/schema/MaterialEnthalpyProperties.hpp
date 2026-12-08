#pragma once

#include "phase-change/schema/PhaseChangeProperties.hpp"

namespace derivean::simulation::materialEnthalpy {

struct MaterialEnthalpyProperties {
    double solidSpecificHeatJoulesPerKilogramKelvin;
    double liquidSpecificHeatJoulesPerKilogramKelvin;
    phaseChange::PhaseChangeProperties fusion;
};

} // namespace derivean::simulation::materialEnthalpy
