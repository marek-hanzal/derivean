#pragma once

#include "equilibrium/schema/Model.hpp"

#include <vector>

namespace derivean::simulation::equilibrium::detail {

using Vector = std::vector<double>;

struct Problem {
    const Model& model;
    const Amounts& atoms;
    double pressurePascals;
    double temperatureKelvin;
    double atomMoles;
    double volumePerAtomMole;
    double energyPerAtomMole;
    double energyScale;
    std::vector<std::vector<std::size_t>> phases;
    std::vector<std::size_t> elements;
    Vector targets;
};

} // namespace derivean::simulation::equilibrium::detail
