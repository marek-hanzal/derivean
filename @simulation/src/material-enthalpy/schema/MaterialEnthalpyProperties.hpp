#pragma once

#include "material-enthalpy/schema/SolidHeatCapacityBand.hpp"
#include "phase-change/schema/PhaseChangeProperties.hpp"

#include <span>

namespace derivean::simulation::materialEnthalpy {

struct MaterialEnthalpyProperties {
    double solidSpecificHeatJoulesPerKilogramKelvin;
    double liquidSpecificHeatJoulesPerKilogramKelvin;
    phaseChange::PhaseChangeProperties fusion;
    // Contiguous bands starting at 0 K. Above the last band, use the reference solid heat capacity.
    std::span<const SolidHeatCapacityBand> lowerSolidHeatCapacityBands{};
};

} // namespace derivean::simulation::materialEnthalpy
