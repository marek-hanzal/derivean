#pragma once

#include "equilibrium/schema/MolarState.hpp"
#include "equilibrium/schema/Species.hpp"

#include <functional>
#include <span>

namespace derivean::simulation::equilibrium {

struct Model {
    std::span<const Species> species;
    // Return false outside the calibrated range. Never clamp pressure or temperature.
    std::function<bool(double pressurePascals, double temperatureKelvin, std::span<MolarState>)> evaluate;
};

} // namespace derivean::simulation::equilibrium
