#pragma once
#include <vector>

namespace derivean::simulation::thermodynamics {
// At one pressure. Include every covered branch boundary once, even between two solids.
struct TemperatureRange {
    double minimumTemperatureKelvin;
    double maximumTemperatureKelvin;
    std::vector<double> transitionTemperaturesKelvin{};
};
} // namespace derivean::simulation::thermodynamics
