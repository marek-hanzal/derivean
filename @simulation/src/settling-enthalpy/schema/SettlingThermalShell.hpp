#pragma once

#include "mixture-cooling/schema/MixtureEquilibrium.hpp"

namespace derivean::simulation::settlingEnthalpy {

struct SettlingThermalShell {
    double dispersedVolumeFraction;
    double thermalEnthalpyJoules;
    double depositedHeatJoules;
    mixtureCooling::MixtureEquilibrium equilibrium;
};

} // namespace derivean::simulation::settlingEnthalpy
