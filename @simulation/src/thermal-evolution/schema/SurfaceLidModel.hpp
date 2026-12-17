#pragma once

#include <vector>

namespace derivean::simulation::thermalEvolution {

// Per-cell radiative and Stefan-integral conductive surface boundary-layer parameters.
// Interior cells have radiationCoefficientsWattsPerKelvinFourth == 0.0; surface cells with
// areaConductivitiesWattsMetersPerKelvin == 0.0 fall back to bare isothermal surface radiation (T_skin == T_cell).
struct SurfaceLidModel {
    std::vector<double> radiationCoefficientsWattsPerKelvinFourth;
    std::vector<double> areaConductivitiesWattsMetersPerKelvin;
    std::vector<double> halfCellThicknessMeters;
    std::vector<double> continentalBlanketingThicknessMeters;
    std::vector<double> moltenSkinThicknessMeters;
    std::vector<double> lockupTemperaturesKelvin;
    std::vector<double> specificHeatCapacitiesJoulesPerKilogramKelvin;
    std::vector<double> latentHeatsOfFusionJoulesPerKilogram;
    std::vector<double> meltPercolationThresholds;
};

struct SurfaceLidBalance {
    double skinTemperatureKelvin = 0.0;
    double emittedPowerWatts = 0.0;
    double emittedPowerDerivativeWattsPerKelvin = 0.0;
    double effectiveLidConductanceWattsPerKelvin = 0.0;
    double conductiveLidThicknessMeters = 0.0;
};

} // namespace derivean::simulation::thermalEvolution
