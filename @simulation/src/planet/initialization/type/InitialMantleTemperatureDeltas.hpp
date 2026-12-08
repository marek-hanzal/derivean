#pragma once

#include <vector>

namespace derivean::simulation::planet {

struct InitialMantleTemperatureDeltas {
    std::vector<double> upperKelvin;
    std::vector<double> lowerKelvin;
    std::vector<double> broadUpperKelvin;
};

} // namespace derivean::simulation::planet
