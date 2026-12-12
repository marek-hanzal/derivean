#pragma once

namespace derivean::simulation::interior {

struct MeltIsotherm {
    double temperatureKelvin;
    double densityKilogramsPerCubicMeter;
    double bulkModulusPascals;
    double pressureSlope;
};

} // namespace derivean::simulation::interior
