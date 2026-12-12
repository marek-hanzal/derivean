#pragma once

namespace derivean::simulation::magma {

struct MantleCell {
    double temperatureKelvin;
    double densityAnomalyKilogramsPerCubicMeter;
    double buoyancyMetersPerSecondSquared;
};

} // namespace derivean::simulation::magma
