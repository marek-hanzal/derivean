#include "material/fn/MaterialCatalog.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace derivean::simulation::material {

MaterialProperties getMaterialProperties(MaterialIdentifier materialIdentifier) noexcept {
    switch (materialIdentifier) {
        case MaterialIdentifier::SilicateMagma:
            // Terrestrial ultramafic/basaltic magma ocean baseline (Solomatov 2000; Elkins-Tanton 2012).
            return MaterialProperties{
                "Silicate Magma",
                2200.0,
                2900.0,
                3.0e-5,
                1200.0,
                1400.0,
                1750.0,
            };
        case MaterialIdentifier::Void:
        default:
            return MaterialProperties{
                "Void",
                0.0,
                0.0,
                0.0,
                0.0,
                0.0,
                0.0,
            };
    }
}

double computeSilicateMeltViscosityPascalSeconds(double temperatureKelvin) noexcept {
    // Vogel-Fulcher-Tammann relation: log10(eta) = A + B / (T - C)
    // Parameterized for dry mafic/ultramafic terrestrial magma ocean melt
    // (Giordano, Russell & Dingwell 2008): A = -4.55, B = 5200 K, C = 580 K.
    // Yields ~0.04 Pa*s at 2500 K, ~0.46 Pa*s at 2200 K, ~7.4 Pa*s at 1900 K, ~1.5e3 Pa*s at 1500 K.
    constexpr double parameterA = -4.55;
    constexpr double parameterB = 5200.0;
    constexpr double parameterC = 580.0;
    constexpr double minimumEffectiveTemperatureKelvin = 700.0;
    const double clampedTemperatureKelvin = std::max(temperatureKelvin, minimumEffectiveTemperatureKelvin);
    const double log10Viscosity = parameterA + parameterB / (clampedTemperatureKelvin - parameterC);
    const double clampedLog10Viscosity = std::clamp(log10Viscosity, -3.0, 12.0);
    return std::exp(clampedLog10Viscosity * std::numbers::ln10);
}

double computeMaterialDensityKilogramsPerCubicMeter(
    MaterialIdentifier materialIdentifier,
    double temperatureKelvin
) noexcept {
    const MaterialProperties properties = getMaterialProperties(materialIdentifier);
    if (properties.referenceDensityKilogramsPerCubicMeter <= 0.0) {
        return 0.0;
    }
    const double temperatureOffsetKelvin = temperatureKelvin - properties.referenceTemperatureKelvin;
    const double expansionFactor = 1.0 - properties.thermalExpansionPerKelvin * temperatureOffsetKelvin;
    const double clampedExpansionFactor = std::clamp(expansionFactor, 0.5, 1.5);
    return properties.referenceDensityKilogramsPerCubicMeter * clampedExpansionFactor;
}

} // namespace derivean::simulation::material
