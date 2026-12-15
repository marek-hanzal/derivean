#pragma once

#include <vector>

namespace derivean::simulation::thermalEvolution {

// Per-cell radiative and conductive surface boundary-layer conductance parameters.
// Interior cells have radiationCoefficientWattsPerKelvinFourth == 0.0; surface cells with
// solidLidConductanceWattsPerKelvin == 0.0 fall back to bare isothermal surface radiation (T_skin == T_cell).
struct SurfaceLidModel {
    std::vector<double> radiationCoefficientsWattsPerKelvinFourth;
    std::vector<double> solidLidConductancesWattsPerKelvin;
    std::vector<double> moltenLidConductancesWattsPerKelvin;
    std::vector<double> meltPercolationThresholds;
};

struct SurfaceLidBalance {
    double skinTemperatureKelvin = 0.0;
    double emittedPowerWatts = 0.0;
    double emittedPowerDerivativeWattsPerKelvin = 0.0;
    double effectiveLidConductanceWattsPerKelvin = 0.0;
};

} // namespace derivean::simulation::thermalEvolution
