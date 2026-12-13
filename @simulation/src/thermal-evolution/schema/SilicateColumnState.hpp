#pragma once

#include "world-balance/schema/MaterialBalance.hpp"

#include "silicate-thermal/schema/SilicateMeltingInterval.hpp"
#include <vector>

namespace derivean::simulation::planet {

// Private working arrays in radial interval, surface cell order.
// The committed inventory owns every quantity between ticks.
struct SilicateColumnState {
    std::vector<world::QuantityCount> massCounts;
    std::vector<double> massKilograms;
    std::vector<world::QuantityCount> energyCounts;
    std::vector<double> temperatureKelvin;
    std::vector<double> meltMassFraction;
    std::vector<SilicateMeltingInterval> meltingIntervals;
    double conductivityWattsPerMeterKelvin{};
    std::vector<double> heightMeters{};
    std::vector<double> basalDisplacementsMeters{};
};

} // namespace derivean::simulation::planet
