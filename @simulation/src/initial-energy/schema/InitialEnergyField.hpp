#pragma once

#include "initial-energy/schema/InitialEnergyWave.hpp"

#include <array>

namespace derivean::simulation::planet {

struct InitialEnergyField {
    std::array<InitialEnergyWave, 8> waves{};
};

} // namespace derivean::simulation::planet
