#pragma once

namespace derivean::simulation::magma {

struct MantleCell {
    double temperatureKelvin;
    double bulkDensityKilogramsPerCubicMeter;
    double densityAnomalyKilogramsPerCubicMeter;
    double buoyancyMetersPerSecondSquared;
    double pressurePascals{};
    double speedMetersPerSecond{};
    double soundSpeedMetersPerSecond{};
    double viscosityPascalSeconds{};
};

} // namespace derivean::simulation::magma
