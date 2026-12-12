#pragma once

namespace derivean::simulation::magma {

struct MantleCell {
    double temperatureKelvin;
    double bulkDensityKilogramsPerCubicMeter;
    double densityAnomalyKilogramsPerCubicMeter;
    double buoyancyMetersPerSecondSquared;
};

} // namespace derivean::simulation::magma
