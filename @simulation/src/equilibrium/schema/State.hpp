#pragma once

#include "equilibrium/schema/PhaseStock.hpp"

#include <vector>

namespace derivean::simulation::equilibrium {

struct State {
    double pressurePascals{};
    double temperatureKelvin{};
    double volumeCubicMeters{};
    double internalEnergyJoules{};
    double gibbsJoules{};
    std::vector<double> speciesMoles;
    double massKilograms{};
    double enthalpyJoules{};
    std::vector<PhaseStock> phases;
};

} // namespace derivean::simulation::equilibrium
