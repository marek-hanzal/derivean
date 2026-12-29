#pragma once

#include <array>

namespace derivean::engine::stratifiedContinuum {

// 100% data-driven reactive solute species row for Steefel & Lasaga (1994)
// transition-state kinetic dissolution and diagenetic pore cementation.
struct ReactiveSoluteSpeciesRow {
    double referenceEquilibriumConcentrationKilogramsPerCubicMeter = 0.50;
    double referenceTemperatureKelvin = 293.15;
    double solubilityTemperatureSlopePerKelvin = 0.005;
    double solubilityPressureFactorPerMegapascal = 0.02;
    double referenceKineticRateKilogramsPerSquareMeterPerSecond = 1.0e-7;
    double activationTemperatureKelvin = 4'500.0;
    double precipitatedSolidDensityKilogramsPerCubicMeter = 2'710.0;
    double cementationEffectiveness = 1.0;
    double maximumSoluteConcentrationKilogramsPerCubicMeter = 500.0;
    std::array<double, 3U> precipitateAlbedoRedGreenBlue{0.44, 0.38, 0.30};
    double precipitateAlbedoBlendScale = 0.25;
    double precipitateRoughnessDelta = -0.08;
};

} // namespace derivean::engine::stratifiedContinuum
