#pragma once

namespace derivean::simulation::planet {

struct LavaContact {
    double specificEnergyJoulesPerKilogram{};
    double groundTemperatureKelvin{};
    double conductivityWattsPerMeterKelvin{};
    double densityKilogramsPerCubicMeter{};
};

} // namespace derivean::simulation::planet
