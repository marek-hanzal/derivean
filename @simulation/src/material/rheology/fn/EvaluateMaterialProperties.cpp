#include "material/fn/MaterialCatalog.hpp"
#include "material/fn/LiquidWaterViscosity.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace derivean::simulation::material {

double computeDynamicViscosityPascalSeconds(
    MaterialIdentifier materialIdentifier,
    double temperatureKelvin
) noexcept {
    const MaterialProperties properties = getMaterialProperties(materialIdentifier);
    switch (properties.rheologyModel) {
        case RheologyModel::NewtonianFluid: {
            if (extractBaseMaterial(materialIdentifier) == MaterialIdentifier::Water) {
                return computeLiquidWaterViscosityPascalSeconds(temperatureKelvin);
            }
            return std::max(properties.referenceDynamicViscosityPascalSeconds, 1.0e-6);
        }
        case RheologyModel::VogelFulcherTammannMelt: {
            // Giordano, Russell & Dingwell (2008): log10(eta) = A + B / (T - C).
            const double clampedTemperature = std::max(temperatureKelvin, properties.vogelFulcherConstantC + 120.0);
            const double log10Viscosity = std::clamp(
                properties.vogelFulcherConstantA +
                    properties.vogelFulcherConstantB / (clampedTemperature - properties.vogelFulcherConstantC),
                -3.0,
                12.0
            );
            return std::pow(10.0, log10Viscosity);
        }
        case RheologyModel::GranularCoulomb:
            return std::max(properties.referenceDynamicViscosityPascalSeconds, 0.1);
        case RheologyModel::RigidSolid:
            return 1.0e12;
    }
    return 1.0;
}

double computeMaterialDensityKilogramsPerCubicMeter(
    MaterialIdentifier materialIdentifier,
    double temperatureKelvin
) noexcept {
    const MaterialProperties properties = getMaterialProperties(materialIdentifier);
    const double temperatureOffset = temperatureKelvin - properties.referenceTemperatureKelvin;
    const double expansionFactor = std::clamp(1.0 - properties.thermalExpansionPerKelvin * temperatureOffset, 0.5, 1.5);
    return properties.referenceDensityKilogramsPerCubicMeter * expansionFactor;
}

double computeCoulombFrictionTangent(MaterialIdentifier materialIdentifier) noexcept {
    const MaterialProperties properties = getMaterialProperties(materialIdentifier);
    if (properties.rheologyModel != RheologyModel::GranularCoulomb) {
        return 0.0;
    }
    const double angleRadians = std::clamp(properties.frictionAngleDegrees, 0.0, 65.0) * (std::numbers::pi / 180.0);
    return std::tan(angleRadians);
}

} // namespace derivean::simulation::material
