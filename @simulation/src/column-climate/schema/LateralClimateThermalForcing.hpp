#pragma once

#include <vector>

namespace derivean::simulation::columnClimate {

// Coupled lateral atmospheric/oceanic heat transport, elevation-attenuated greenhouse, and snow-cover forcing (SI).
struct LateralClimateThermalForcing {
    std::vector<double> lateralHeatFluxWattsPerSquareMeter;
    std::vector<double> localGreenhouseFactor;
    std::vector<double> elevationLapseCoolingKelvin;
    std::vector<double> terrestrialSnowCoverFraction;
    std::vector<double> oceanBasalHeatFluxWattsPerSquareMeter;
    double edgeHeatFluxCheckResidualWatts = 0.0;
};

} // namespace derivean::simulation::columnClimate
