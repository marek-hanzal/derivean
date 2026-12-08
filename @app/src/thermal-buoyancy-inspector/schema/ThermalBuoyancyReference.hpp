#pragma once

#include <array>

namespace derivean::application::ui {

struct ThermalBuoyancyReference {
    double cellSideMeters;
    double centerDepthMeters;
    double gravityMetersPerSecondSquared;
    double ambientDensityKilogramsPerCubicMeter;
    double ambientTemperatureKelvin;
    double volumetricThermalExpansionPerKelvin;
    std::array<double, 3> sampleTemperaturesKelvin;
};

} // namespace derivean::application::ui
