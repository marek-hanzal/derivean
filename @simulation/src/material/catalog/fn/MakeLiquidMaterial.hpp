#pragma once

#include "material/type/MaterialProperties.hpp"
#include "material/catalog/type/SilicateMeltVogelFulcherParameters.hpp"

namespace derivean::simulation::material {

constexpr MaterialProperties makeLiquid(
    std::string_view displayName,
    RheologyModel rheologyModel,
    std::uint32_t surfaceColorHex,
    double surfaceRoughness,
    double thermalEmissivity,
    double transparencyFactor,
    double densityKilogramsPerCubicMeter,
    double referenceTemperatureKelvin,
    double thermalConductivityWattsPerMeterKelvin,
    double specificHeatCapacityJoulesPerKilogramKelvin,
    double solidusTemperatureKelvin,
    double liquidusTemperatureKelvin,
    double latentHeatFusionJoulesPerKilogram,
    double referenceDynamicViscosityPascalSeconds,
    double surfaceTensionNewtonsPerMeter,
    SilicateMeltVogelFulcherParameters vogelFulcherParameters,
    double refractiveIndexRelativeToAir = MaterialProperties{}.refractiveIndexRelativeToAir
) noexcept {
    MaterialProperties properties{};
    properties.displayName = displayName;
    properties.phase = MaterialPhase::Liquid;
    properties.origin = MaterialOrigin::Fluid;
    properties.rheologyModel = rheologyModel;
    properties.drySurfaceColorHex = surfaceColorHex;
    properties.surfaceRoughness = surfaceRoughness;
    properties.thermalEmissivity = thermalEmissivity;
    properties.transparencyFactor = transparencyFactor;
    properties.refractiveIndexRelativeToAir = refractiveIndexRelativeToAir;
    properties.referenceDensityKilogramsPerCubicMeter = densityKilogramsPerCubicMeter;
    properties.thermalExpansionPerKelvin = (rheologyModel == RheologyModel::NewtonianFluid) ? 2.1e-4 : 3.0e-5;
    properties.frictionAngleDegrees = 0.0;
    properties.slidingFrictionCoefficient = 0.0;
    properties.referenceTemperatureKelvin = referenceTemperatureKelvin;
    properties.thermalConductivityWattsPerMeterKelvin = thermalConductivityWattsPerMeterKelvin;
    properties.specificHeatCapacityJoulesPerKilogramKelvin = specificHeatCapacityJoulesPerKilogramKelvin;
    properties.solidusTemperatureKelvin = solidusTemperatureKelvin;
    properties.liquidusTemperatureKelvin = liquidusTemperatureKelvin;
    properties.latentHeatFusionJoulesPerKilogram = latentHeatFusionJoulesPerKilogram;
    properties.referenceDynamicViscosityPascalSeconds = referenceDynamicViscosityPascalSeconds;
    properties.vogelFulcherConstantA = vogelFulcherParameters.constantA;
    properties.vogelFulcherConstantB = vogelFulcherParameters.constantB;
    properties.vogelFulcherConstantC = vogelFulcherParameters.constantC;
    properties.surfaceTensionNewtonsPerMeter = surfaceTensionNewtonsPerMeter;
    properties.basalDragCoefficient = 0.0025;
    return properties;
}

} // namespace derivean::simulation::material
