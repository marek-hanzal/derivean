#pragma once

#include "phase-change/schema/EnthalpyLossInversion.hpp"

namespace derivean::simulation::coolingChannel {

struct CoolingChannelEnthalpyCurve {
    double solidusKelvin;
    double specificHeatCapacityJoulesPerKilogramKelvin;
    phaseChange::EnthalpyLossInversion inversion;
};

} // namespace derivean::simulation::coolingChannel
