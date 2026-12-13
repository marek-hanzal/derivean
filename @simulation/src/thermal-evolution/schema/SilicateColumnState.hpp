#pragma once

#include "world-balance/schema/MaterialBalance.hpp"

#include <vector>

namespace derivean::simulation::planet {

// Private working arrays in radial interval, surface cell order.
// The committed inventory owns every quantity between ticks.
struct SilicateColumnState {
    std::vector<double> massKilograms;
    std::vector<world::QuantityCount> energyCounts;
    std::vector<double> temperatureKelvin;
    std::vector<double> layerPressurePascals;
    double conductivityWattsPerMeterKelvin{};
};

} // namespace derivean::simulation::planet
