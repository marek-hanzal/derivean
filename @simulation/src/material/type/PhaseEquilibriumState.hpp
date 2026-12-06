#pragma once

#include "material/type/MaterialIdentifier.hpp"

namespace derivean::simulation::material {

// Thermodynamic phase state derived uniquely from conserved specific enthalpy (Lebrun et al. 2013).
struct PhaseEquilibriumState {
    double temperatureKelvin = 2250.0;
    double solidFraction = 0.0;
    double meltFraction = 1.0;
    MaterialIdentifier effectiveMaterialIdentifier = MaterialIdentifier::SilicateMagma;
    bool isRheologicallyLocked = false;
};

} // namespace derivean::simulation::material
